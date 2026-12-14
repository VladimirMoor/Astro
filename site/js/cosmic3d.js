// Настоящие 3D-ячейки Вороного галактик SDSS и случайных точек (data/cosmic_cells.json, cosmic-web/cells3d_export.py).
// Две панели с общей камерой: слева галактики, справа случайные точки той же плотности; на узком экране — вкладки.
// Ячейки слегка сжаты к своей точке, чтобы видеть внутрь; цвет — объём полной ячейки; ползунок оставляет ячейки
// с выбранным числом граней. Наведение показывает число граней и объём.
import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';

const SHRINK = 0.84;
const NARROW = 700;
const reduce = matchMedia('(prefers-reduced-motion: reduce)').matches;
let dataP = null;

const TXT = {
  ru: {
    gal: 'галактики SDSS', rnd: 'случайные точки', all: 'все', faces: 'граней', drag: 'тяните — вращать, колесо — масштаб',
    small: 'маленькие ячейки · скопления', big: 'большие · пустоты', obs: 'стрелка — к наблюдателю', cut: ' · обрезана рамкой',
    filt: n => `только ячейки с ${n} гранями`, cnt: (a, b) => `${a} из ${b}`, badge: 'данные SDSS DR17 · 3D',
  },
  en: {
    gal: 'SDSS galaxies', rnd: 'random points', all: 'all', faces: 'faces', drag: 'drag to rotate, scroll to zoom',
    small: 'small cells · clusters', big: 'large · voids', obs: 'arrow points to the observer', cut: ' · clipped by the frame',
    filt: n => `only cells with ${n} faces`, cnt: (a, b) => `${a} of ${b}`, badge: 'SDSS DR17 data · 3D',
  },
};

// тёмно-синий (большие ячейки) → светло-жёлтый (маленькие)
const STOPS = ['#241a66', '#3f2384', '#6a2a8c', '#a3367f', '#d8525f', '#f2843f', '#f9be5a', '#fdf0a6'].map(c => new THREE.Color(c));
function cmap(x) {
  x = Math.min(1, Math.max(0, x)) * (STOPS.length - 1);
  const i = Math.min(STOPS.length - 2, Math.floor(x));
  return STOPS[i].clone().lerp(STOPS[i + 1], x - i);
}

function buildPanel(cells, scale, lvRange, Fsel) {
  const group = new THREE.Group();
  const pos = [], col = [], tri2cell = [], edge = [], ghost = [], pts = [];
  const [lo, hi] = lvRange;
  let shown = 0;
  cells.forEach((c, ci) => {
    const g = c.g, v = c.v;
    const on = Fsel == null || c.F === Fsel;
    pts.push(g[0] * scale, g[1] * scale, g[2] * scale);
    const P = k => {
      const s = on ? SHRINK : 1;
      return [(g[0] + (v[3 * k] - g[0]) * s) * scale, (g[1] + (v[3 * k + 1] - g[1]) * s) * scale, (g[2] + (v[3 * k + 2] - g[2]) * s) * scale];
    };
    if (!on) {
      c.f.forEach(f => f.forEach((k, j) => ghost.push(...P(k), ...P(f[(j + 1) % f.length]))));
      return;
    }
    shown++;
    const color = cmap((hi - c.lv) / (hi - lo));
    c.f.forEach(f => {
      const a = P(f[0]);
      for (let j = 1; j < f.length - 1; j++) {
        pos.push(...a, ...P(f[j]), ...P(f[j + 1]));
        for (let r = 0; r < 3; r++) col.push(color.r, color.g, color.b);
        tri2cell.push(ci);
      }
      f.forEach((k, j) => edge.push(...P(k), ...P(f[(j + 1) % f.length])));
    });
  });
  const geo = new THREE.BufferGeometry();
  geo.setAttribute('position', new THREE.Float32BufferAttribute(pos, 3));
  geo.setAttribute('color', new THREE.Float32BufferAttribute(col, 3));
  geo.computeVertexNormals();
  const mesh = new THREE.Mesh(geo, new THREE.MeshStandardMaterial({ vertexColors: true, flatShading: true, roughness: 0.6, metalness: 0.05, side: THREE.DoubleSide }));
  mesh.userData.tri2cell = tri2cell;
  group.add(mesh);
  const eg = new THREE.BufferGeometry();
  eg.setAttribute('position', new THREE.Float32BufferAttribute(edge, 3));
  group.add(new THREE.LineSegments(eg, new THREE.LineBasicMaterial({ color: 0x070a16, transparent: true, opacity: 0.55 })));
  if (ghost.length) {
    const gg = new THREE.BufferGeometry();
    gg.setAttribute('position', new THREE.Float32BufferAttribute(ghost, 3));
    group.add(new THREE.LineSegments(gg, new THREE.LineBasicMaterial({ color: 0x8fb8ff, transparent: true, opacity: 0.07, depthWrite: false })));
  }
  const pg = new THREE.BufferGeometry();
  pg.setAttribute('position', new THREE.Float32BufferAttribute(pts, 3));
  group.add(new THREE.Points(pg, new THREE.PointsMaterial({ color: 0xffe2a8, size: 2.2, sizeAttenuation: false, transparent: true, opacity: Fsel == null ? 0.0 : 0.5 })));
  group.userData = { mesh, shown };
  return group;
}

function frameBox(scene, half, thick) {
  // рамка слоя и стрелка к наблюдателю (ось −Y)
  const b = new THREE.LineSegments(new THREE.EdgesGeometry(new THREE.BoxGeometry(2 * half, 2 * half, 2 * thick)),
    new THREE.LineBasicMaterial({ color: 0x8fb8ff, transparent: true, opacity: 0.18 }));
  scene.add(b);
  const arrow = new THREE.ArrowHelper(new THREE.Vector3(0, -1, 0), new THREE.Vector3(0, -half - 0.05, 0), 0.32, 0x8fb8ff, 0.1, 0.06);
  arrow.line.material.transparent = true; arrow.line.material.opacity = 0.6;
  scene.add(arrow);
}

function init(box, lang) {
  const T = TXT[lang] || TXT.en;
  box.classList.add('c3d');
  box.innerHTML = `
    <div class="c3d-stage"></div>
    <div class="c3d-tabs"><button data-p="0" class="on">${T.gal}</button><button data-p="1">${T.rnd}</button></div>
    <div class="c3d-name l">${T.gal} <span></span></div><div class="c3d-name r">${T.rnd} <span></span></div>
    <div class="illus">${T.badge}</div>
    <div class="c3d-tip"></div>
    <div class="c3d-bar">
      <label class="c3d-f"><span class="c3d-fl">${T.faces}: <b>${T.all}</b></span>
        <input type="range" min="0" max="1" step="1" value="0"></label>
      <div class="c3d-leg"><i></i><span>${T.small}</span><span>${T.big}</span></div>
      <div class="c3d-hint">${T.drag} · ${T.obs}</div>
    </div>`;
  const stage = box.querySelector('.c3d-stage');
  const tip = box.querySelector('.c3d-tip');
  const slider = box.querySelector('input');
  const flab = box.querySelector('.c3d-fl b');
  box.querySelector('.c3d-leg i').style.background = `linear-gradient(90deg, ${[...STOPS].reverse().map(c => '#' + c.getHexString()).join(',')})`;

  let renderer;
  try {
    renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true });
  } catch (e) {
    return false;
  }
  renderer.setPixelRatio(Math.min(devicePixelRatio, 2));
  stage.appendChild(renderer.domElement);
  renderer.setScissorTest(true);

  const camera = new THREE.PerspectiveCamera(32, 1, 0.1, 100);
  const controls = new OrbitControls(camera, renderer.domElement);
  controls.enableDamping = true;
  controls.autoRotate = !reduce;
  controls.autoRotateSpeed = 0.5;
  controls.minDistance = 1.6;
  controls.maxDistance = 9;
  let userZoomed = false;
  controls.addEventListener('start', () => { controls.autoRotate = false; });
  renderer.domElement.addEventListener('wheel', () => { userZoomed = true; }, { passive: true });

  const scenes = [0, 1].map(() => {
    const s = new THREE.Scene();
    s.add(new THREE.HemisphereLight(0xffffff, 0x2a3050, 1.3));
    const key = new THREE.DirectionalLight(0xffffff, 1.6); key.position.set(3, -4, 6);
    const rim = new THREE.DirectionalLight(0xffffff, 0.5); rim.position.set(-4, 3, -3);
    s.add(key, rim);
    return s;
  });

  let panels = [null, null], narrow = false, active = 0, W = 1, H = 1, data = null;
  const names = box.querySelectorAll('.c3d-name span');

  function rebuild(Fsel) {
    const { meta } = data;
    const scale = 1 / meta.half_xy;
    const all = data.galaxies.concat(data.random).map(c => c.lv).sort((a, b) => a - b);
    const range = [all[Math.floor(all.length * 0.02)], all[Math.floor(all.length * 0.98)]];
    [data.galaxies, data.random].forEach((cells, k) => {
      if (panels[k]) {
        scenes[k].remove(panels[k]);
        panels[k].traverse(o => { o.geometry?.dispose(); o.material?.dispose(); });
      }
      panels[k] = buildPanel(cells, scale, range, Fsel);
      panels[k].userData.cells = cells;
      scenes[k].add(panels[k]);
      names[k].textContent = '· ' + (Fsel == null ? cells.length : T.cnt(panels[k].userData.shown, cells.length));
    });
  }

  function resize() {
    W = stage.clientWidth || 1;
    narrow = W < NARROW;
    H = narrow ? Math.round(Math.min(480, W * 0.9)) : Math.round(Math.min(560, W * 0.5));
    stage.style.height = H + 'px';
    renderer.setSize(W, H, false);
    box.classList.toggle('narrow', narrow);
    camera.aspect = (narrow ? W : W / 2) / H;
    camera.updateProjectionMatrix();
    // на узких кадрах отодвинуть камеру, чтобы слой помещался по ширине
    const want = 3.3 * Math.max(1, 1.3 / camera.aspect);
    if (!userZoomed) camera.position.setLength(want);
  }

  function view(k) { return narrow ? [0, 0, W, H] : [k * W / 2, 0, W / 2, H]; }

  function render() {
    renderer.setClearColor(0x000000, 0);
    renderer.clear();
    const ks = narrow ? [active] : [0, 1];
    ks.forEach(k => {
      const [x, y, w, h] = view(k);
      renderer.setViewport(x, y, w, h);
      renderer.setScissor(x, y, w, h);
      renderer.render(scenes[k], camera);
    });
  }

  // наведение: какая ячейка под курсором
  const ray = new THREE.Raycaster();
  const mouse = new THREE.Vector2();
  function hover(e) {
    if (!data) return;
    const r = renderer.domElement.getBoundingClientRect();
    const px = e.clientX - r.left, py = e.clientY - r.top;
    const k = narrow ? active : (px < W / 2 ? 0 : 1);
    const [x0, , w] = view(k);
    mouse.set(((px - x0) / w) * 2 - 1, -(py / H) * 2 + 1);
    ray.setFromCamera(mouse, camera);
    const hit = ray.intersectObject(panels[k].userData.mesh)[0];
    if (!hit) { tip.style.opacity = 0; return; }
    const c = panels[k].userData.cells[panels[k].userData.mesh.userData.tri2cell[hit.faceIndex]];
    const V = Math.pow(10, c.lv);
    const vol = V >= 1000 ? (lang === 'ru' ? (V / 1000).toFixed(1).replace('.', ',') + ' тыс.' : (V / 1000).toFixed(1) + 'k') : Math.round(V);
    tip.innerHTML = `<b>${c.F}</b> ${T.faces} · <b>${vol}</b> ${lang === 'ru' ? 'Мпк³' : 'Mpc³'}${c.cut ? T.cut : ''}`;
    tip.style.left = Math.min(px + 14, W - 230) + 'px';
    tip.style.top = Math.max(py - 30, 6) + 'px';
    tip.style.opacity = 1;
  }
  renderer.domElement.addEventListener('pointermove', hover);
  renderer.domElement.addEventListener('pointerleave', () => { tip.style.opacity = 0; });

  box.querySelectorAll('.c3d-tabs button').forEach(b => b.addEventListener('click', () => {
    active = +b.dataset.p;
    box.querySelectorAll('.c3d-tabs button').forEach(x => x.classList.toggle('on', x === b));
  }));

  let Fvals = [];
  slider.addEventListener('input', () => {
    const i = +slider.value;
    const F = i === 0 ? null : Fvals[i - 1];
    flab.textContent = F == null ? T.all : F;
    rebuild(F);
  });

  // камера: слой виден сверху под наклоном, наблюдатель внизу кадра
  camera.up.set(0, 0, 1);
  camera.position.set(0.75, -2.5, 1.95);
  controls.target.set(0, 0, 0);

  resize();
  camera.position.setLength(3.3 * Math.max(1, 1.3 / camera.aspect));
  new ResizeObserver(resize).observe(stage);

  let visible = false;
  new IntersectionObserver(es => { visible = es[0].isIntersecting; }, { rootMargin: '100px' }).observe(box);
  const loop = () => {
    if (!box.isConnected) {
      renderer.dispose();
      panels.forEach(p => p && p.traverse(o => { o.geometry?.dispose(); o.material?.dispose(); }));
      return;
    }
    requestAnimationFrame(loop);
    if (!visible) return;
    controls.update();
    render();
  };

  dataP = dataP || fetch('data/cosmic_cells.json').then(r => r.json());
  dataP.then(d => {
    data = d;
    // значения F, у которых в обеих панелях есть хотя бы по 3 ячейки
    const cnt = cells => cells.reduce((m, c) => (m[c.F] = (m[c.F] || 0) + 1, m), {});
    const a = cnt(d.galaxies), b = cnt(d.random);
    Fvals = Object.keys(a).map(Number).filter(f => a[f] >= 3 && (b[f] || 0) >= 3).sort((x, y) => x - y);
    slider.max = Fvals.length;
    scenes.forEach(s => frameBox(s, 1, d.meta.half_t / d.meta.half_xy));
    rebuild(null);
    requestAnimationFrame(loop);
  });
  return true;
}

function cosmic3d(box, lang) {
  let ok = false;
  try { ok = init(box, lang); } catch (e) { console.error(e); }
  if (!ok) {
    // без WebGL — прежняя двумерная иллюстрация
    box.classList.remove('c3d');
    box.innerHTML = '<canvas></canvas><div class="label"></div>';
    window.Anim.voronoi(box, lang);
  }
}

window.Anim = window.Anim || {};
window.Anim.cosmic3d = cosmic3d;
dispatchEvent(new Event('cosmic3d-ready'));
