// Сборка страницы из CONTENT и data/charts.json; переключатель языка; появление разделов при прокрутке.
(function () {
  const C = window.CONTENT;
  const params = new URLSearchParams(location.search);
  let lang = params.get("lang") || localStorage.getItem("lang") || ((navigator.language || "en").startsWith("ru") ? "ru" : "en");
  if (lang !== "ru" && lang !== "en") lang = "en";
  let charts = null, jobs = [], lastW = 0;
  const t = o => (o && typeof o === "object" ? o[lang] ?? o.en : o);
  const ICON = {
    new: '<svg viewBox="0 0 16 16"><path fill="currentColor" d="M8 1l2 4.5 5 .6-3.7 3.4 1 4.9L8 12 3.7 14.4l1-4.9L1 6.1l5-.6z"/></svg>',
    partial: '<svg viewBox="0 0 16 16"><circle cx="8" cy="8" r="6.5" fill="none" stroke="currentColor" stroke-width="1.6"/><path fill="currentColor" d="M8 1.5a6.5 6.5 0 010 13z"/></svg>',
    disputed: '<svg viewBox="0 0 16 16"><path fill="none" stroke="currentColor" stroke-width="1.6" d="M8 2l6.5 11.5h-13z"/><path fill="currentColor" d="M7.2 6h1.6v4H7.2zM7.2 11h1.6v1.5H7.2z"/></svg>',
    null: '<svg viewBox="0 0 16 16"><circle cx="8" cy="8" r="6.5" fill="none" stroke="currentColor" stroke-width="1.6"/><path stroke="currentColor" stroke-width="1.6" d="M4 12L12 4"/></svg>',
    candidate: '<svg viewBox="0 0 16 16"><circle cx="8" cy="8" r="3" fill="currentColor"/><circle cx="8" cy="8" r="6.5" fill="none" stroke="currentColor" stroke-width="1.2"/></svg>',
  };
  const badgeClass = k => (k === "candidate" ? "partial" : k);

  function hero() {
    document.getElementById("hero-title").innerHTML = t(C.hero.title);
    document.getElementById("hero-sub").textContent = t(C.hero.sub);
    document.getElementById("hero-stats").innerHTML = C.hero.stats.map(s => `<div class="stat"><b>${lang === "en" ? s.v.replace(/ /g, ",") : s.v}</b><span>${t(s.l)}</span></div>`).join("");
    document.getElementById("hint").textContent = t(C.hero.hint);
    document.getElementById("nav").innerHTML = C.nav.map(([id, l]) => `<a href="#${id}">${t(l)}</a>`).join("");
    document.getElementById("toc").innerHTML = C.sections.map(s => `<a href="#${s.id}"><div class="k">${t(s.kicker)}</div><div class="t">${t(s.title)}</div>${s.status.map(([k]) => `<span class="badge ${badgeClass(k)}">${ICON[k]}${t(C.status[k])}</span>`).join("")}</a>`).join("");
    document.getElementById("foot").innerHTML = `<p>${t(C.footer)}</p><p><a href="https://github.com/VladimirMoor/Astro">github.com/VladimirMoor/Astro</a></p>`;
    document.documentElement.lang = lang;
    document.querySelectorAll(".lang button").forEach(b => b.classList.toggle("on", b.dataset.l === lang));
  }

  function section(s) {
    const sec = document.createElement("section");
    sec.className = "finding";
    sec.id = s.id;
    const nums = (s.numbers || []).map(n => `<div class="num"><b>${lang === "en" && n.vEn ? n.vEn : n.v}</b><span>${t(n.l)}</span></div>`).join("");
    sec.innerHTML = `
      <div class="reveal">
        <div class="kicker">${t(s.kicker)}</div>
        <h2>${t(s.title)}</h2>
        <div>${s.status.map(([k]) => `<span class="badge ${badgeClass(k)}">${ICON[k]}${t(C.status[k])}</span>`).join("")}</div>
        <p class="status-note">${s.status.map(([, n]) => t(n)).join(" · ")}</p>
        <p class="lead">${t(s.lead)}</p>
        ${nums ? `<div class="numbers">${nums}</div>` : ""}
        <div class="body">${t(s.body).map(p => `<p>${p}</p>`).join("")}</div>
      </div>
      <div class="viz"></div>
      ${s.figures && s.figures.length ? `<div class="figs reveal">${s.figures.map(f => `<figure><img loading="lazy" src="${f.src}" alt="${t(f.cap)}"><figcaption>${t(f.cap)}</figcaption></figure>`).join("")}</div>` : ""}
      <div class="links reveal">${(s.links || []).map(l => `<a href="${l.href}" target="_blank" rel="noopener">${t(l.l)} ↗</a>`).join("")}</div>
      ${s.sources ? `<p class="sources reveal">${t(s.sources)}</p>` : ""}`;
    const viz = sec.querySelector(".viz");
    const items = s.viz || [];
    // анимация и первый график рядом, если их два; иначе друг под другом
    items.forEach((v, i) => {
      const p = document.createElement("div");
      p.className = "panel reveal";
      p.innerHTML = `<h3>${t(v.title)}</h3><p class="sub">${t(v.sub)}</p>`;
      if (v.anim) {
        const box = document.createElement("div");
        box.className = "anim";
        box.innerHTML = `<canvas></canvas><div class="label"></div><div class="illus">${lang === "ru" ? (v.anim === "dust" ? "иллюстрация · масштаб сильно преувеличен" : "иллюстрация") : (v.anim === "dust" ? "illustration · greatly exaggerated" : "illustration")}</div>`;
        p.appendChild(box);
        viz.appendChild(p);
        // cosmic3d приходит отдельным модулем (three.js) и может загрузиться позже
        const run = () => window.Anim[v.anim](box, lang);
        requestAnimationFrame(() => (window.Anim[v.anim] ? run() : addEventListener(v.anim + "-ready", run, { once: true })));
      } else {
        const ch = document.createElement("div");
        p.appendChild(ch);
        if (v.caveat) { const c = document.createElement("p"); c.className = "caveat"; c.textContent = t(v.caveat); p.appendChild(c); }
        viz.appendChild(p);
        jobs.push([ch, v.chart]);
      }
    });
    return sec;
  }

  function drawCharts() {
    lastW = innerWidth;
    jobs.forEach(([ch, key]) => window.Charts.render(ch, charts[key], lang));
  }

  function render() {
    hero();
    const main = document.getElementById("main");
    main.innerHTML = "";
    jobs = [];
    C.sections.forEach((s, i) => {
      if (i) { const hr = document.createElement("hr"); hr.className = "sep"; main.appendChild(hr); }
      main.appendChild(section(s));
    });
    drawCharts();
    const io = new IntersectionObserver(es => es.forEach(e => { if (e.isIntersecting) { e.target.classList.add("in"); io.unobserve(e.target); } }), { threshold: 0.08 });
    document.querySelectorAll(".reveal").forEach(n => io.observe(n));
    document.querySelectorAll("figure").forEach(f => f.addEventListener("click", () => {
      const lb = document.getElementById("lightbox");
      lb.querySelector("img").src = f.querySelector("img").src;
      lb.classList.add("on");
    }));
    if (location.hash) { const n = document.querySelector(location.hash); if (n) n.scrollIntoView(); }
  }

  document.querySelectorAll(".lang button").forEach(b => b.addEventListener("click", () => {
    if (b.dataset.l === lang) return;
    lang = b.dataset.l;
    localStorage.setItem("lang", lang);
    const y = scrollY;
    render();
    scrollTo(0, y);
  }));
  document.getElementById("lightbox").addEventListener("click", e => e.currentTarget.classList.remove("on"));

  let rt;
  addEventListener("resize", () => { clearTimeout(rt); rt = setTimeout(() => { if (charts && Math.abs(innerWidth - lastW) > 40) drawCharts(); }, 200); });

  // подсветка текущего раздела в меню
  addEventListener("scroll", () => {
    let cur = null;
    document.querySelectorAll("section.finding").forEach(s => { if (s.getBoundingClientRect().top < 140) cur = s.id; });
    document.querySelectorAll("#nav a").forEach(a => a.classList.toggle("on", a.getAttribute("href") === "#" + cur));
  }, { passive: true });

  window.Anim.starfield(document.getElementById("stars"));
  fetch("data/charts.json").then(r => r.json()).then(d => { charts = d; render(); });
})();
