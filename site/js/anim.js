// Анимации-пояснения (это иллюстрации, не данные): звёздное небо, луч зрения сквозь клочковатое облако,
// сдвиг транзитов по времени, ячейки Вороного у скоплений и у случайных точек.
(function () {
  const reduce = window.matchMedia("(prefers-reduced-motion: reduce)").matches;

  function fit(canvas, h) {
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const w = canvas.clientWidth;
    canvas.width = w * dpr;
    canvas.height = h * dpr;
    canvas.style.height = h + "px";
    const ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    return { ctx, w, h };
  }

  function rng(seed) {
    let s = seed >>> 0;
    return () => ((s = (s * 1664525 + 1013904223) >>> 0) / 4294967296);
  }

  // запускает цикл, только пока элемент виден
  function loop(node, step) {
    let on = false, raf = 0, t0 = 0;
    const tick = t => { if (!on) return; step((t - t0) / 1000); raf = requestAnimationFrame(tick); };
    new IntersectionObserver(es => es.forEach(e => {
      if (e.isIntersecting && !on) { on = true; t0 = performance.now() - (node._t || 0) * 1000; raf = requestAnimationFrame(tick); }
      else if (!e.isIntersecting && on) { on = false; cancelAnimationFrame(raf); }
    }), { threshold: 0.05 }).observe(node);
  }

  // ---------- звёздное небо в обложке ----------
  function starfield(canvas) {
    const R = rng(7);
    let st = fit(canvas, canvas.parentElement.clientHeight);
    const stars = Array.from({ length: 520 }, () => ({ x: R(), y: R(), z: 0.2 + R() * 0.8, p: R() * 6.28, hue: R() }));
    const draw = t => {
      const { ctx, w, h } = st;
      ctx.clearRect(0, 0, w, h);
      const g = ctx.createRadialGradient(w * 0.7, h * 0.35, 0, w * 0.7, h * 0.35, w * 0.7);
      g.addColorStop(0, "rgba(90,70,170,0.22)"); g.addColorStop(0.5, "rgba(40,60,140,0.08)"); g.addColorStop(1, "rgba(0,0,0,0)");
      ctx.fillStyle = g; ctx.fillRect(0, 0, w, h);
      for (const s of stars) {
        const x = ((s.x + t * 0.004 * s.z) % 1) * w, y = s.y * h;
        const a = 0.35 + 0.65 * s.z * (0.75 + 0.25 * Math.sin(t * 1.3 + s.p));
        const r = 0.4 + s.z * 1.3;
        ctx.fillStyle = s.hue < 0.15 ? `rgba(255,200,160,${a})` : s.hue > 0.85 ? `rgba(170,200,255,${a})` : `rgba(235,238,255,${a})`;
        ctx.beginPath(); ctx.arc(x, y, r, 0, 6.283); ctx.fill();
      }
    };
    window.addEventListener("resize", () => { st = fit(canvas, canvas.parentElement.clientHeight); draw(0); });
    if (reduce) draw(0); else loop(canvas, draw);
  }

  // ---------- шум для облака ----------
  function noiseField(W, H, seed) {
    const R = rng(seed), out = new Float32Array(W * H);
    let amp = 1, total = 0;
    for (let cell = 160; cell >= 3; cell = Math.floor(cell / 2)) {
      const gw = Math.ceil(W / cell) + 2, gh = Math.ceil(H / cell) + 2, grid = new Float32Array(gw * gh);
      for (let i = 0; i < grid.length; i++) grid[i] = R();
      for (let y = 0; y < H; y++) {
        const gy = y / cell, iy = Math.floor(gy), fy = gy - iy, sy = fy * fy * (3 - 2 * fy);
        for (let x = 0; x < W; x++) {
          const gx = x / cell, ix = Math.floor(gx), fx = gx - ix, sx = fx * fx * (3 - 2 * fx);
          const a = grid[iy * gw + ix], b = grid[iy * gw + ix + 1], c = grid[(iy + 1) * gw + ix], d = grid[(iy + 1) * gw + ix + 1];
          out[y * W + x] += amp * (a + (b - a) * sx + (c - a) * sy + (a - b - c + d) * sx * sy);
        }
      }
      total += amp; amp *= 0.62; // неглубокий спектр: мелкая структура заметна
    }
    for (let i = 0; i < out.length; i++) out[i] /= total;
    return out;
  }

  // ---------- луч зрения сквозь облако ----------
  function dust(box, lang) {
    const canvas = box.querySelector("canvas");
    const H = 400, cloudH = 270;
    let st = fit(canvas, H);
    const FW = 2600, FH = cloudH;
    const field = noiseField(FW, FH, 11);
    const off = document.createElement("canvas");
    off.width = FW; off.height = FH;
    const octx = off.getContext("2d"), img = octx.createImageData(FW, FH);
    const R = rng(3);
    for (let i = 0; i < FW * FH; i++) {
      const d = Math.max(0, (field[i] - 0.38) * 2.4); // плотность пыли
      const a = Math.min(1, d * 1.15);
      img.data[4 * i] = 120 * a + 6; img.data[4 * i + 1] = 72 * a + 8; img.data[4 * i + 2] = 46 * a + 20; img.data[4 * i + 3] = 255;
    }
    for (let k = 0; k < 900; k++) { // фоновые звёзды, приглушённые пылью
      const x = Math.floor(R() * FW), y = Math.floor(R() * FH), i = y * FW + x;
      const dim = Math.exp(-Math.max(0, (field[i] - 0.38) * 2.4) * 3.5);
      const v = 255 * dim * (0.4 + 0.6 * R());
      img.data[4 * i] = Math.max(img.data[4 * i], v); img.data[4 * i + 1] = Math.max(img.data[4 * i + 1], v * 0.95); img.data[4 * i + 2] = Math.max(img.data[4 * i + 2], v * 0.9);
    }
    octx.putImageData(img, 0, 0);
    const curve = [];
    const speed = 14; // пикселей в секунду
    const T = 26; // секунд на «5,5 года»
    let t = 0;
    const label = box.querySelector(".label");
    const draw = time => {
      t = time;
      box._t = time;
      const { ctx, w } = st;
      const sxp = (t * speed) % (FW - w - 10);
      ctx.drawImage(off, sxp, 0, w, cloudH, 0, 0, w, cloudH);
      const starX = Math.round(w * 0.5), starY = Math.round(cloudH * 0.55);
      const d = Math.max(0, (field[starY * FW + Math.round(sxp + starX)] - 0.38) * 2.4);
      const mag = 2.0 * d; // A_G в «звёздных величинах» (иллюстрация)
      const bright = Math.exp(-mag * 0.9);
      const glow = ctx.createRadialGradient(starX, starY, 0, starX, starY, 22);
      glow.addColorStop(0, `rgba(255,240,210,${0.9 * bright + 0.1})`); glow.addColorStop(1, "rgba(255,200,150,0)");
      ctx.fillStyle = glow; ctx.beginPath(); ctx.arc(starX, starY, 22, 0, 6.283); ctx.fill();
      ctx.strokeStyle = "rgba(143,184,255,0.9)"; ctx.lineWidth = 1.5;
      ctx.beginPath(); ctx.arc(starX, starY, 30, 0, 6.283); ctx.stroke();
      // путь луча за «5,5 года»
      ctx.strokeStyle = "rgba(143,184,255,0.55)"; ctx.setLineDash([4, 4]);
      ctx.beginPath(); ctx.moveTo(starX, starY + 42); ctx.lineTo(starX + speed * T * 0.25, starY + 42); ctx.stroke(); ctx.setLineDash([]);
      ctx.fillStyle = "rgba(167,174,203,0.95)"; ctx.font = "12px Inter, sans-serif";
      ctx.fillText(lang === "ru" ? "← облако смещается относительно луча на ~15 а.е. за 5,5 года" : "← the cloud slides ~15 AU across the sightline in 5.5 yr", starX + 6, starY + 58);
      // кривая блеска
      const y0 = cloudH + 12, ph = H - y0 - 12;
      ctx.fillStyle = "#070b18"; ctx.fillRect(0, cloudH, w, H - cloudH);
      curve.push(mag);
      if (curve.length > w - 80) curve.shift();
      const mn = 0, mx = Math.max(1.6, ...curve);
      ctx.strokeStyle = "#262e52"; ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(60, y0 + ph); ctx.lineTo(w - 12, y0 + ph); ctx.stroke();
      ctx.strokeStyle = "#ffcf8a"; ctx.lineWidth = 2; ctx.beginPath();
      curve.forEach((v, i) => { const x = 60 + i, y = y0 + 6 + (v - mn) / (mx - mn) * (ph - 12); i ? ctx.lineTo(x, y) : ctx.moveTo(x, y); });
      ctx.stroke();
      ctx.fillStyle = "rgba(167,174,203,0.9)";
      ctx.save(); ctx.translate(16, y0 + ph / 2 + 30); ctx.rotate(-Math.PI / 2);
      ctx.fillText(lang === "ru" ? "блеск звезды" : "star brightness", 0, 0); ctx.restore();
      ctx.fillText(lang === "ru" ? "ярче ↑" : "brighter ↑", w - 80, y0 + 14);
      if (label) label.innerHTML = lang === "ru"
        ? `Поглощение пылью сейчас: <b>${mag.toFixed(2).replace(".", ",")}</b> зв. вел.`
        : `Dust extinction now: <b>${mag.toFixed(2)}</b> mag`;
    };
    window.addEventListener("resize", () => { st = fit(canvas, H); draw(t); });
    if (reduce) draw(3); else loop(box, draw);
  }

  // ---------- транзиты, приходящие не по расписанию ----------
  function ttv(box, lang) {
    const canvas = box.querySelector("canvas");
    const H = 330;
    let st = fit(canvas, H);
    const P = 4.0; // секунд на виток
    const A = 0.9; // амплитуда сдвига, доли витка × P
    const draw = t => {
      box._t = t;
      const { ctx, w } = st;
      ctx.clearRect(0, 0, w, H);
      const n = Math.floor(t / P), ph = (t % P) / P;
      const shift = A * Math.sin(2 * Math.PI * n / 9) * 0.12; // сдвиг этого транзита
      const cx = w * 0.27, cy = 110, rs = 62;
      const g = ctx.createRadialGradient(cx - 15, cy - 15, 5, cx, cy, rs);
      g.addColorStop(0, "#fff4d6"); g.addColorStop(0.7, "#ffc36b"); g.addColorStop(1, "#e47c2a");
      ctx.fillStyle = g; ctx.beginPath(); ctx.arc(cx, cy, rs, 0, 6.283); ctx.fill();
      // планета пересекает диск со сдвигом во времени
      const xp = cx + (ph - 0.5 - shift) * 520;
      ctx.fillStyle = "#0b0f22"; ctx.beginPath(); ctx.arc(xp, cy + 10, 13, 0, 6.283); ctx.fill();
      // кривая блеска текущего витка
      const lx = w * 0.52, lw = w * 0.44, ly = 40, lh = 120;
      ctx.strokeStyle = "#262e52"; ctx.strokeRect(lx, ly, lw, lh);
      const expected = lx + lw * 0.5, actual = lx + lw * (0.5 + shift);
      ctx.setLineDash([4, 4]); ctx.strokeStyle = "rgba(143,184,255,0.8)";
      ctx.beginPath(); ctx.moveTo(expected, ly); ctx.lineTo(expected, ly + lh); ctx.stroke(); ctx.setLineDash([]);
      ctx.strokeStyle = "#ffcf8a"; ctx.lineWidth = 2; ctx.beginPath();
      for (let i = 0; i <= 200; i++) {
        const f = i / 200, x = lx + lw * f;
        if (f > ph) break;
        const depth = Math.abs(f - 0.5 - shift) < 0.06 ? 1 : Math.abs(f - 0.5 - shift) < 0.075 ? 0.5 : 0;
        const y = ly + 30 + depth * 50;
        i ? ctx.lineTo(x, y) : ctx.moveTo(x, y);
      }
      ctx.stroke(); ctx.lineWidth = 1;
      ctx.fillStyle = "rgba(143,184,255,0.95)"; ctx.font = "12px Inter, sans-serif";
      ctx.fillText(lang === "ru" ? "по расписанию" : "on schedule", expected + 5, ly + lh - 8);
      // O−C по прошлым транзитам
      const ox = 60, oy = 210, ow = w - 90, oh = 95;
      ctx.strokeStyle = "#262e52"; ctx.beginPath(); ctx.moveTo(ox, oy + oh / 2); ctx.lineTo(ox + ow, oy + oh / 2); ctx.stroke();
      ctx.fillStyle = "rgba(167,174,203,0.9)";
      ctx.fillText(lang === "ru" ? "раньше / позже расписания" : "early / late vs schedule", ox, oy - 6);
      for (let k = 0; k <= n; k++) {
        const s = A * Math.sin(2 * Math.PI * k / 9) * 0.12;
        const x = ox + (k % 40) * (ow / 40), y = oy + oh / 2 - s / 0.12 * (oh / 2 - 6);
        if (k < n - 39) continue;
        ctx.fillStyle = k === n ? "#ffcf8a" : "#338ced";
        ctx.beginPath(); ctx.arc(x, y, k === n ? 5 : 3.5, 0, 6.283); ctx.fill();
      }
    };
    window.addEventListener("resize", () => { st = fit(canvas, H); draw(box._t || 0); });
    if (reduce) draw(P * 3.5); else loop(box, draw);
  }

  // ---------- ячейки Вороного: скопления против случайных точек ----------
  function voronoiCells(pts, w, h) {
    return pts.map((p, i) => {
      let poly = [[0, 0], [w, 0], [w, h], [0, h]];
      const near = pts.map((q, j) => [j, (q[0] - p[0]) ** 2 + (q[1] - p[1]) ** 2]).filter(a => a[0] !== i).sort((a, b) => a[1] - b[1]);
      for (const [j, d2] of near) {
        let rmax = 0;
        for (const v of poly) rmax = Math.max(rmax, (v[0] - p[0]) ** 2 + (v[1] - p[1]) ** 2);
        if (d2 > 4 * rmax) break;
        const q = pts[j], mx = (p[0] + q[0]) / 2, my = (p[1] + q[1]) / 2, nx = q[0] - p[0], ny = q[1] - p[1];
        const side = v => (v[0] - mx) * nx + (v[1] - my) * ny;
        const out = [];
        for (let k = 0; k < poly.length; k++) {
          const a = poly[k], b = poly[(k + 1) % poly.length], sa = side(a), sb = side(b);
          if (sa <= 0) out.push(a);
          if (sa * sb < 0) { const f = sa / (sa - sb); out.push([a[0] + f * (b[0] - a[0]), a[1] + f * (b[1] - a[1])]); }
        }
        poly = out;
        if (poly.length < 3) break;
      }
      return poly;
    });
  }

  function voronoi(box, lang) {
    const canvas = box.querySelector("canvas");
    const H = 330;
    let st = fit(canvas, H);
    const R = rng(5), N = 150;
    const mk = clustered => Array.from({ length: N }, (_, i) => {
      if (!clustered) return { x: R(), y: R(), vx: (R() - .5) * .01, vy: (R() - .5) * .01 };
      const c = [[.25, .3], [.7, .25], [.55, .7], [.2, .75], [.85, .65]][i % 5];
      const fil = R() < 0.35, f = R();
      const base = fil ? [c[0] + (0.5 - c[0]) * f, c[1] + (0.5 - c[1]) * f] : c;
      const s = fil ? 0.025 : 0.06;
      const gx = () => (R() + R() + R() - 1.5) * s * 1.4;
      return { x: base[0] + gx(), y: base[1] + gx(), vx: (R() - .5) * .006, vy: (R() - .5) * .006 };
    });
    const sets = [mk(true), mk(false)];
    const colors = ["#0b2a5c", "#123b7a", "#1a4f99", "#2366b8", "#338ced", "#5aa5f2", "#8cc2f7", "#bfdcfb"];
    const draw = t => {
      box._t = t;
      const { ctx, w } = st;
      ctx.clearRect(0, 0, w, H);
      const pw = (w - 30) / 2, ph = H - 40;
      sets.forEach((pts, k) => {
        const x0 = 10 + k * (pw + 10), y0 = 30;
        const P = pts.map(p => [((p.x + p.vx * Math.sin(t * .6 + p.x * 9)) % 1 + 1) % 1 * pw, ((p.y + p.vy * Math.cos(t * .5 + p.y * 7)) % 1 + 1) % 1 * ph]);
        const cells = voronoiCells(P, pw, ph);
        ctx.save(); ctx.translate(x0, y0);
        cells.forEach(poly => {
          if (poly.length < 3) return;
          let area = 0;
          for (let i = 0; i < poly.length; i++) { const a = poly[i], b = poly[(i + 1) % poly.length]; area += a[0] * b[1] - b[0] * a[1]; }
          area = Math.abs(area) / 2;
          const lv = Math.log10(area / (pw * ph / N));
          const ci = Math.max(0, Math.min(7, Math.round(3.5 - lv * 3)));
          ctx.fillStyle = colors[ci];
          ctx.strokeStyle = "#070a16"; ctx.lineWidth = 1.5;
          ctx.beginPath(); poly.forEach((v, i) => i ? ctx.lineTo(v[0], v[1]) : ctx.moveTo(v[0], v[1])); ctx.closePath(); ctx.fill(); ctx.stroke();
        });
        ctx.fillStyle = "#ffe2a8";
        P.forEach(p => { ctx.beginPath(); ctx.arc(p[0], p[1], 1.8, 0, 6.283); ctx.fill(); });
        ctx.restore();
        ctx.fillStyle = "rgba(233,236,247,0.95)"; ctx.font = "600 13px Inter, sans-serif";
        ctx.fillText(k === 0 ? (lang === "ru" ? "как у галактик: скопления и нити" : "galaxy-like: clusters and filaments") : (lang === "ru" ? "случайные точки" : "random points"), x0, 20);
      });
    };
    window.addEventListener("resize", () => { st = fit(canvas, H); draw(box._t || 0); });
    if (reduce) draw(0); else loop(box, draw);
  }

  window.Anim = { starfield, dust, ttv, voronoi };
})();
