// Простые SVG-графики без библиотек: точки с ошибками, линии, логарифмические оси, подсказки,
// переключение рядов в легенде, таблица данных; анимация появления при прокрутке.
(function () {
  const NS = "http://www.w3.org/2000/svg";
  const el = (tag, attrs = {}, parent) => {
    const e = document.createElementNS(NS, tag);
    for (const k in attrs) e.setAttribute(k, attrs[k]);
    if (parent) parent.appendChild(e);
    return e;
  };
  const tr = (o, lang) => (o && typeof o === "object" && (o.ru || o.en) ? o[lang] || o.en : o);
  const fmt = (v, n, lang) => (v == null ? "—" : (+v).toFixed(n).replace(".", lang === "ru" ? "," : "."));

  function niceTicks(min, max, count = 5) {
    const span = max - min;
    const step0 = Math.pow(10, Math.floor(Math.log10(span / count)));
    const err = (count / span) * step0;
    const step = step0 * (err <= 0.15 ? 10 : err <= 0.35 ? 5 : err <= 0.75 ? 2 : 1);
    const out = [];
    for (let v = Math.ceil(min / step) * step; v <= max + 1e-9; v += step) out.push(+v.toFixed(10));
    return out;
  }

  function marker(g, kind, x, y, r, color, hollow) {
    const fill = hollow ? "var(--surface)" : color;
    const common = { fill, stroke: hollow ? color : "var(--surface)", "stroke-width": hollow ? 2 : 1.5 };
    switch (kind) {
      case "square": return el("rect", { x: x - r * 0.85, y: y - r * 0.85, width: r * 1.7, height: r * 1.7, rx: 1.5, ...common }, g);
      case "diamond": return el("path", { d: `M${x},${y - r * 1.2}L${x + r * 1.2},${y}L${x},${y + r * 1.2}L${x - r * 1.2},${y}Z`, ...common }, g);
      case "triangle": return el("path", { d: `M${x},${y - r * 1.2}L${x + r * 1.1},${y + r * 0.8}L${x - r * 1.1},${y + r * 0.8}Z`, ...common }, g);
      case "triangle-down": return el("path", { d: `M${x},${y + r * 1.2}L${x + r * 1.1},${y - r * 0.8}L${x - r * 1.1},${y - r * 0.8}Z`, ...common }, g);
      case "cross": return el("path", { d: `M${x - r * .4},${y - r}h${r * .8}v${r * .6}h${r * .6}v${r * .8}h-${r * .6}v${r * .6}h-${r * .8}v-${r * .6}h-${r * .6}v-${r * .8}h${r * .6}Z`, ...common }, g);
      case "x": return el("path", { d: `M${x - r},${y - r}L${x + r},${y + r}M${x + r},${y - r}L${x - r},${y + r}`, stroke: color, "stroke-width": 3, fill: "none", "stroke-linecap": "round" }, g);
      default: return el("circle", { cx: x, cy: y, r, ...common }, g);
    }
  }

  function legendHTML(series, lang, hidden) {
    const box = document.createElement("div");
    box.className = "legend";
    series.forEach((s, i) => {
      const sp = document.createElement("span");
      if (hidden.has(i)) sp.className = "off";
      if (s.model || s.line && !s.marker) {
        sp.innerHTML = `<i style="background:${s.color};border-radius:2px;height:3px;vertical-align:3px"></i>${tr(s.name, lang)}`;
      } else {  // тот же значок, что на графике
        const svg = el("svg", { viewBox: "0 0 16 16", width: 14, height: 14, class: "lg-mk" });
        marker(svg, s.marker, 8, 8, 5, s.color, s.hollow);
        sp.appendChild(svg);
        sp.appendChild(document.createTextNode(tr(s.name, lang)));
      }
      sp.dataset.i = i;
      box.appendChild(sp);
    });
    return box;
  }

  function tableHTML(spec, lang) {
    const t = document.createElement("table");
    t.className = "data";
    const xl = tr(spec.x.label, lang), yl = tr(spec.y.label, lang);
    t.innerHTML = `<tr><th>${lang === "ru" ? "ряд" : "series"}</th><th>${xl}</th><th>${yl}</th><th>±</th></tr>` +
      spec.series.filter(s => !s.model).flatMap(s => s.points.map(p =>
        `<tr><td>${tr(s.name, lang)}</td><td>${fmt(p[0], spec.xfmt ?? 2, lang)}</td><td>${fmt(p[1], spec.yfmt ?? 2, lang)}</td><td>${p[2] == null ? "" : fmt(p[2], spec.yfmt ?? 2, lang)}</td></tr>`)).join("");
    return t;
  }

  // ширина SVG = ширина блока в пикселях, чтобы шрифт не мельчал на телефоне
  const width = root => Math.max(320, Math.min(760, Math.round(root.clientWidth || 640)));

  function xy(root, spec, lang) {
    root.innerHTML = "";
    root.classList.add("chart");
    const W = width(root), H = spec.height || 380, m = { l: 58, r: 16, t: 14, b: 52 };
    const hidden = new Set();
    const all = spec.series.flatMap(s => s.points);
    const xs = all.map(p => p[0]), ys = all.flatMap(p => p[2] != null ? [p[1] - p[2], p[1] + p[2]] : [p[1]]);
    let x0 = spec.x.min ?? Math.min(...xs), x1 = spec.x.max ?? Math.max(...xs);
    let y0 = spec.y.min ?? Math.min(...ys), y1 = spec.y.max ?? Math.max(...ys);
    if (spec.x.min == null && !spec.x.log) { const p = (x1 - x0) * 0.04; x0 -= p; x1 += p; }
    if (spec.y.min == null && !spec.y.log) { const p = (y1 - y0) * 0.06; y0 -= p; y1 += p; }
    const sx = spec.x.log ? v => m.l + (Math.log(v) - Math.log(x0)) / (Math.log(x1) - Math.log(x0)) * (W - m.l - m.r)
      : v => m.l + (v - x0) / (x1 - x0) * (W - m.l - m.r);
    const sy = spec.y.log ? v => H - m.b - (Math.log(v) - Math.log(y0)) / (Math.log(y1) - Math.log(y0)) * (H - m.t - m.b)
      : v => H - m.b - (v - y0) / (y1 - y0) * (H - m.t - m.b);
    const svg = el("svg", { viewBox: `0 0 ${W} ${H}`, role: "img", "aria-label": tr(spec.y.label, lang) });
    const ax = el("g", { class: "axis" }, svg);
    const xt = spec.x.ticks || niceTicks(x0, x1, W < 480 ? 4 : 6), yt = spec.y.ticks || niceTicks(y0, y1, 5);
    yt.forEach(v => {
      if (v < y0 || v > y1) return;
      el("line", { x1: m.l, x2: W - m.r, y1: sy(v), y2: sy(v), class: v === 0 ? "zero" : "gridl" }, ax);
      el("text", { x: m.l - 8, y: sy(v) + 4, "text-anchor": "end", class: "tick" }, ax).textContent = fmt(v, Number.isInteger(v) ? 0 : (spec.y.tickfmt ?? 1), lang);
    });
    xt.forEach(v => {
      if (v < x0 || v > x1) return;
      el("line", { x1: sx(v), x2: sx(v), y1: m.t, y2: H - m.b, class: "gridl", opacity: .5 }, ax);
      el("text", { x: sx(v), y: H - m.b + 18, "text-anchor": "middle", class: "tick" }, ax).textContent = fmt(v, Number.isInteger(v) ? 0 : (spec.x.tickfmt ?? 1), lang);
    });
    el("text", { x: (m.l + W - m.r) / 2, y: H - 10, "text-anchor": "middle", class: "alabel" }, ax).textContent = tr(spec.x.label, lang);
    el("text", { x: 14, y: (m.t + H - m.b) / 2, transform: `rotate(-90 14 ${(m.t + H - m.b) / 2})`, "text-anchor": "middle", class: "alabel" }, ax).textContent = tr(spec.y.label, lang);
    if (spec.ref && spec.ref.type === "power") {
      const r = spec.ref, pts = [];
      for (let i = 0; i <= 20; i++) { const x = r.x0 * Math.pow(r.x1 / r.x0, i / 20); pts.push(`${sx(x)},${sy(r.y0 * Math.pow(x / r.x0, r.k))}`); }
      el("polyline", { points: pts.join(" "), fill: "none", stroke: "#8890b5", "stroke-dasharray": "5 5", "stroke-width": 1.3 }, svg);
      el("text", { x: sx(r.x0) + 6, y: sy(r.y0) + 18, "text-anchor": "start", class: "tick" }, svg).textContent = r.label;
    }
    const layer = el("g", {}, svg);
    const targets = [];
    function draw() {
      layer.innerHTML = "";
      targets.length = 0;
      spec.series.forEach((s, i) => {
        if (hidden.has(i)) return;
        const g = el("g", { class: "series" }, layer);
        const pts = s.points.filter(p => p[0] >= x0 && p[0] <= x1);
        if (s.line && pts.length > 1) {
          const d = pts.map((p, k) => `${k ? "L" : "M"}${sx(p[0]).toFixed(1)},${sy(Math.max(p[1], spec.y.log ? y0 : -1e9)).toFixed(1)}`).join("");
          const path = el("path", { d, fill: "none", stroke: s.color, "stroke-width": s.model ? 2.2 : 2, "stroke-dasharray": s.dash ? "6 5" : "", opacity: s.model ? .85 : 1, "stroke-linejoin": "round" }, g);
          path.classList.add("drawline");
        }
        if (s.model) return;
        pts.forEach(p => {
          const X = sx(p[0]), Y = sy(p[1]);
          if (p[2] != null) {
            const ya = sy(spec.y.log ? Math.max(p[1] - p[2], y0) : p[1] - p[2]), yb = sy(p[1] + p[2]);
            el("line", { x1: X, x2: X, y1: Math.min(ya, H - m.b), y2: Math.max(yb, m.t), stroke: s.color, "stroke-width": 1.4, opacity: .75 }, g);
          }
          if (p[4] != null) {  // горизонтальная ошибка, если есть
            el("line", { x1: Math.max(sx(p[0] - p[4]), m.l), x2: Math.min(sx(p[0] + p[4]), W - m.r), y1: Y, y2: Y, stroke: s.color, "stroke-width": 1.4, opacity: .75 }, g);
          }
          const r = s.r || spec.r || (s.points.length > 60 ? 3 : 4.5);
          marker(g, s.marker, X, Y, r, s.color, s.hollow).classList.add("pt");
          targets.push({ X, Y, s, p });
        });
      });
    }
    draw();
    root.appendChild(svg);
    const tip = document.createElement("div");
    tip.className = "tip";
    root.appendChild(tip);
    svg.addEventListener("mousemove", ev => {
      const b = svg.getBoundingClientRect(), k = W / b.width;
      const mx = (ev.clientX - b.left) * k, my = (ev.clientY - b.top) * k;
      let best = null, bd = 30 * 30;
      for (const t of targets) { const d = (t.X - mx) ** 2 + (t.Y - my) ** 2; if (d < bd) { bd = d; best = t; } }
      if (!best) { tip.classList.remove("on"); return; }
      const p = best.p;
      tip.textContent = tr(spec.tip, lang).replace("{name}", tr(best.s.name, lang)).replace("{x}", fmt(p[0], spec.xfmt ?? 2, lang))
        .replace("{y}", fmt(p[1], spec.yfmt ?? 2, lang)).replace("{e}", p[2] == null ? "—" : fmt(p[2], spec.yfmt ?? 2, lang)).replace("{n}", p[3] ?? "—").replace("{ex}", p[4] == null ? "—" : fmt(p[4], spec.xfmt ?? 2, lang));
      tip.style.left = (best.X / k) + "px";
      tip.style.top = (best.Y / k) + "px";
      tip.classList.add("on");
    });
    svg.addEventListener("mouseleave", () => tip.classList.remove("on"));
    if (spec.series.length > 1) {
      const lg = legendHTML(spec.series, lang, hidden);
      lg.addEventListener("click", e => {
        const sp = e.target.closest("span"); if (!sp) return;
        const i = +sp.dataset.i;
        hidden.has(i) ? hidden.delete(i) : hidden.add(i);
        sp.classList.toggle("off");
        draw();
      });
      root.appendChild(lg);
    }
    addTable(root, spec, lang);
  }

  function addTable(root, spec, lang) {
    const btn = document.createElement("button");
    btn.className = "tbl-toggle";
    btn.textContent = lang === "ru" ? "показать числа таблицей" : "show the numbers as a table";
    let tbl = null;
    btn.onclick = () => {
      if (tbl) { tbl.remove(); tbl = null; btn.textContent = lang === "ru" ? "показать числа таблицей" : "show the numbers as a table"; return; }
      tbl = spec.type === "dots" ? dotsTable(spec, lang) : tableHTML(spec, lang);
      root.appendChild(tbl);
      btn.textContent = lang === "ru" ? "скрыть таблицу" : "hide the table";
    };
    root.appendChild(btn);
  }

  function dotsTable(spec, lang) {
    const t = document.createElement("table");
    t.className = "data";
    const dec = spec.dec ?? 2;
    t.innerHTML = `<tr><th></th><th>${spec.vhead ? tr(spec.vhead, lang) : (lang === "ru" ? "отношение" : "ratio")}</th><th>±</th><th>${spec.unit ? tr(spec.unit, lang) : (lang === "ru" ? "пар" : "pairs")}</th></tr>` +
      spec.items.map(it => `<tr><td>${tr(it.name, lang)}</td><td>${fmt(it.v, dec, lang)}</td><td>${fmt(it.e, dec, lang)}</td><td>${it.n}</td></tr>`).join("");
    return t;
  }

  function dots(root, spec, lang) {
    root.innerHTML = "";
    root.classList.add("chart");
    const W = width(root), rowH = 34, narrowN = spec.unit && W < 560, m = { l: W < 480 ? 132 : (spec.labelW || 150), r: narrowN ? 16 : (spec.unit ? 90 : 60), t: 8, b: 56 }, H = m.t + m.b + rowH * spec.items.length;
    const dec = spec.dec ?? 2, unit = spec.unit ? tr(spec.unit, lang) : (lang === "ru" ? "пар" : "pairs");
    const sx = v => m.l + (v - spec.min) / (spec.max - spec.min) * (W - m.l - m.r);
    const svg = el("svg", { viewBox: `0 0 ${W} ${H}` });
    const ax = el("g", { class: "axis" }, svg);
    niceTicks(spec.min, spec.max, W < 480 ? 4 : 6).forEach(v => {
      el("line", { x1: sx(v), x2: sx(v), y1: m.t, y2: H - m.b, class: v === spec.ref ? "zero" : "gridl" }, ax);
      el("text", { x: sx(v), y: H - m.b + 18, "text-anchor": "middle", class: "tick" }, ax).textContent = fmt(v, 1, lang);
    });
    el("line", { x1: sx(spec.ref), x2: sx(spec.ref), y1: m.t, y2: H - m.b, stroke: "#c3c8de", "stroke-width": 1.4 }, ax);
    const lbl = tr(spec.x.label, lang);
    const words = lbl.split(" "), lines = [""];
    words.forEach(w => { if ((lines[lines.length - 1] + " " + w).length > Math.floor(W / 8.5)) lines.push(w); else lines[lines.length - 1] += (lines[lines.length - 1] ? " " : "") + w; });
    lines.forEach((ln, i) => { el("text", { x: (m.l + W - m.r) / 2, y: H - m.b + 36 + i * 14, "text-anchor": "middle", class: "alabel" }, ax).textContent = ln; });
    const tip = document.createElement("div");
    tip.className = "tip";
    spec.items.forEach((it, i) => {
      const y = m.t + rowH * (i + 0.5);
      el("text", { x: m.l - 12, y: y + 4, "text-anchor": "end", class: "alabel" }, svg).textContent = tr(it.name, lang);
      el("line", { x1: sx(it.v - it.e), x2: sx(it.v + it.e), y1: y, y2: y, stroke: it.color, "stroke-width": 2.2 }, svg);
      const mk = marker(svg, it.marker, sx(it.v), y, 6.5, it.color, it.hollow);
      mk.classList.add("pt");
      if (!narrowN) el("text", { x: sx(Math.min(it.v + it.e, spec.max)) + 10, y: y + 4, class: "tick" }, svg).textContent = `${lang === "en" ? String(it.n).replace(/\B(?=(\d{3})+(?!\d))/g, ",") : String(it.n).replace(/\B(?=(\d{3})+(?!\d))/g, " ")} ${unit}`;
      const hit = el("rect", { x: m.l, y: y - rowH / 2, width: W - m.l - m.r, height: rowH, fill: "transparent" }, svg);
      hit.addEventListener("mouseenter", () => {
        const b = svg.getBoundingClientRect(), k = W / b.width;
        tip.textContent = tr(spec.tip, lang).replace("{name}", tr(it.name, lang)).replace("{v}", fmt(it.v, dec, lang)).replace("{e}", fmt(it.e, dec, lang)).replace("{n}", it.n);
        tip.style.left = sx(it.v) / k + "px"; tip.style.top = y / k + "px"; tip.classList.add("on");
      });
      hit.addEventListener("mouseleave", () => tip.classList.remove("on"));
    });
    root.appendChild(svg);
    root.appendChild(tip);
    addTable(root, spec, lang);
  }

  // Направление ускорения Kepler-1130 по Gaia DR4 и положение известного компаньона на небе.
  function vector(root, spec, lang) {
    root.innerHTML = "";
    root.classList.add("chart");
    const W = width(root), narrow = W < 560, R = narrow ? Math.min(120, W / 2 - 60) : 140;
    const cx = narrow ? W / 2 + 20 : 230, cy = R + 40, H = narrow ? 2 * R + 80 + 150 : 360;
    const svg = el("svg", { viewBox: `0 0 ${W} ${H}` });
    [0.33, 0.66, 1].forEach(f => el("circle", { cx, cy, r: R * f, fill: "none", class: "gridl" }, svg));
    el("line", { x1: cx, x2: cx, y1: cy - R - 8, y2: cy + R + 8, class: "gridl" }, svg);
    el("line", { x1: cx - R - 8, x2: cx + R + 8, y1: cy, y2: cy, class: "gridl" }, svg);
    const t = (x, y, s, a = "middle") => { const e = el("text", { x, y, "text-anchor": a, class: "tick" }, svg); e.textContent = s; return e; };
    t(cx, cy - R - 14, lang === "ru" ? "север" : "north"); t(cx - R - 14, cy + 4, lang === "ru" ? "восток" : "east", "end");
    // на небе восток слева: позиционный угол отсчитывается от севера к востоку (против часовой)
    const pos = (pa, r) => [cx - r * Math.sin(pa * Math.PI / 180), cy - r * Math.cos(pa * Math.PI / 180)];
    const defs = el("defs", {}, svg);
    const mk = el("marker", { id: "arr", viewBox: "0 0 10 10", refX: 8, refY: 5, markerWidth: 7, markerHeight: 7, orient: "auto-start-reverse" }, defs);
    el("path", { d: "M0,0L10,5L0,10z", fill: "#e76624" }, mk);
    spec.companions.forEach(c => {
      const [x, y] = pos(c.pa, R * 0.92);
      el("line", { x1: cx, y1: cy, x2: x, y2: y, stroke: "#338ced", "stroke-dasharray": "4 4", "stroke-width": 1.5 }, svg);
      el("circle", { cx: x, cy: y, r: 9, fill: "#338ced", stroke: "var(--surface)", "stroke-width": 2 }, svg);
      t(x + 14, y - 10, (lang === "ru" ? `известный компаньон, ${c.sep.toFixed(1).replace(".", ",")}″` : `known companion, ${c.sep.toFixed(1)}″`), "start").setAttribute("class", "alabel");
    });
    const [ax2, ay2] = pos(spec.acc_pa, R * 0.85);
    const arrow = el("line", { x1: cx, y1: cy, x2: ax2, y2: ay2, stroke: "#e76624", "stroke-width": 4, "marker-end": "url(#arr)", "stroke-linecap": "round" }, svg);
    arrow.classList.add("grow");
    t(ax2 - 10, ay2 + 22, lang === "ru" ? "ускорение звезды (Gaia DR4)" : "stellar acceleration (Gaia DR4)", "end").setAttribute("class", "alabel");
    el("circle", { cx, cy, r: 10, fill: "#ffd27a", stroke: "#fff3d6", "stroke-width": 2 }, svg);
    const info = el("g", {}, svg);
    const lines = lang === "ru" ? [
      `ускорение ${spec.acc_mag.toFixed(3).replace(".", ",")} мсд/год²`,
      `значимость ~70σ`,
      `направление ${spec.acc_pa.toFixed(0)}°, компаньон ${spec.companions[0].pa.toFixed(0)}°`,
      `разница ~165°: тянет не он,`,
      `а близкая звезда Kepler-1130 B`,
      `(лучевые скорости, Weiss+2024)`] : [
      `acceleration ${spec.acc_mag.toFixed(3)} mas/yr²`,
      `significance ~70σ`,
      `direction ${spec.acc_pa.toFixed(0)}°, companion ${spec.companions[0].pa.toFixed(0)}°`,
      `~165° apart: the pull comes from`,
      `the close star Kepler-1130 B`,
      `(radial velocities, Weiss+2024)`];
    lines.forEach((s, i) => { const e = el("text", { x: narrow ? 12 : 420, y: narrow ? 2 * R + 92 + i * 22 : 90 + i * 22, class: i === 3 ? "alabel" : "tick" }, info); e.textContent = s; if (i >= 3) e.setAttribute("fill", "var(--text)"); });
    root.appendChild(svg);
  }

  window.Charts = {
    render(root, spec, lang) {
      if (!spec) { root.textContent = "нет данных"; return; }
      if (spec.type === "xy") xy(root, spec, lang);
      else if (spec.type === "dots") dots(root, spec, lang);
      else if (spec.type === "vector") vector(root, spec, lang);
    },
  };
})();
