"""Проверки устойчивости вывода «при том же числе граней ячейки галактик устроены как у случайных точек».

1. Пальцы Бога: каталог групп SDSS Tempel et al. 2017 (J/A+A/602/A100) даёт для каждой галактики сопутствующее
   расстояние как есть (Dist) и после подавления пальцев Бога (Distcor). Та же объёмно-ограниченная выборка
   и тот же внутренний объём, что в web.py; сравниваются ячейки при Dist и при Distcor.
2. Чувствительность самой статистики: модельные точечные процессы в кубе —
   пуассоновский; кластерный процесс Томаса (с фоном); «модель Вороного» ван де Вейгарта (галактики на рёбрах
   и в вершинах случайного разбиения — нити и узлы); отталкивающий процесс (случайная последовательная упаковка).
Метрики при фиксированном F: доля симметричных ячеек (порядок группы > 1) и число разных типов на 100 ячеек;
сводка — избыток симметрии относительно пуассоновского эталона, взвешенный по распределению F самой выборки.
3. Пороги по яркости M_r < −20.55 … −22 (у ярких галактик возможно «исключение гало» — отталкивание, которое
   дало бы избыток симметрии) и столкновения волокон: из каждой пары ближе 55" или 3' убирается одна галактика.
Выход: data/robustness.json (1, 2), data/robustness_lum.json (3)
"""
import json
import pathlib
import sys
import time

import numpy as np
from scipy.spatial import ConvexHull, Voronoi

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from topology import classify, face_graphs_from_delaunay  # noqa: E402
import web  # noqa: E402

FS = range(8, 21)


def cell_stats(P, core, rng_seed=0):
    vor = Voronoi(P)
    lv = []
    for i in core:
        reg = vor.regions[vor.point_region[i]]
        if -1 in reg or not reg:
            continue
        lv.append(np.log(ConvexHull(vor.vertices[reg]).volume))
    cells = [c for c in classify(face_graphs_from_delaunay(P, set(np.asarray(core).tolist()))) if c]
    F = np.array([c["F"] for c in cells])
    sym = np.array([c["sym"] > 1 for c in cells])
    codes = np.array([c["code"] for c in cells], dtype=object)
    rng = np.random.default_rng(rng_seed)
    byF = {}
    for f in FS:
        m = F == f
        n = int(m.sum())
        if n < 30:
            continue
        d = None
        if n >= 100:  # среднее по 20 случайным подвыборкам по 100
            d = float(np.mean([len(set(codes[m][rng.choice(n, 100, replace=False)])) for _ in range(20)]))
        byF[f] = {"n": n, "sym": float(sym[m].mean()), "distinct_100": d}
    return {"cells": len(cells), "mean_F": float(F.mean()), "sd_F": float(F.std()), "sym": float(sym.mean()),
            "sd_log_volume": float(np.std(lv)), "byF": byF}


def excess(res, ref):
    """Избыток доли симметричных ячеек над эталоном при том же F, взвешенный по числу ячеек выборки; и его ошибка."""
    num = var = tot = 0.0
    for f, b in res["byF"].items():
        r = ref["byF"].get(f)
        if not r:
            continue
        p0 = r["sym"]
        num += b["n"] * (b["sym"] - p0)
        var += b["n"] * p0 * (1 - p0) + b["n"] ** 2 * p0 * (1 - p0) / r["n"]
        tot += b["n"]
    return {"excess_sym": num / tot, "err": float(np.sqrt(var)) / tot}


# ---------- 1. пальцы Бога ----------
def tempel_sample():
    rows = []
    for f in sorted((HERE / "data" / "tempel").glob("t_*.tsv")):
        for line in f.read_text().splitlines():
            if not line or line[0] in "#-" or not line.strip()[0].isdigit():
                continue
            p = line.split("\t")
            try:
                rows.append([float(p[k]) for k in (3, 4, 5, 6, 7, 8, 9)])
            except ValueError:
                continue
    a = np.array(rows)
    z, dist, distc, ra, dec, Mr, mr = a.T
    # объёмно-ограниченная выборка: предел по абсолютной величине — самые слабые галактики, ещё видимые при z = 0.1
    edge = (z > 0.095) & (z < 0.10)
    M_lim = float(np.percentile(Mr[edge], 99.0))
    keep = (Mr < M_lim) & (z > web.Z_MIN) & (z < web.Z_MAX)
    print(f"Tempel: {len(a)} galaxies, volume-limited M_r < {M_lim:.2f}: {keep.sum()}")
    return ra[keep], dec[keep], z[keep], dist[keep], distc[keep], M_lim


def fog_test():
    ra, dec, z, dist, distc, M_lim = tempel_sample()
    core = np.where(web.in_core(ra, dec, z))[0]
    out = {"M_lim": M_lim, "n_sample": int(len(ra)), "n_core": int(len(core))}
    for tag, d in (("redshift_space", dist), ("fog_suppressed", distc)):
        t = time.time()
        out[tag] = cell_stats(web.xyz(ra, dec, d), core)
        print(f"  {tag:15s} F {out[tag]['mean_F']:.2f}±{out[tag]['sd_F']:.2f} sym {out[tag]['sym']:.3f} sd(lnV) {out[tag]['sd_log_volume']:.2f}  ({time.time() - t:.0f} s)")
    # случайные точки в той же области и того же числа
    rng = np.random.default_rng(1)
    n = len(ra)
    d0, d1 = dist.min(), dist.max()
    u = rng.random(n)
    d_r = np.cbrt(d0 ** 3 + u * (d1 ** 3 - d0 ** 3))
    ra_r = rng.uniform(*web.RA, n)
    sd = np.sin(np.radians(web.DEC))
    dec_r = np.degrees(np.arcsin(rng.uniform(*sd, n)))
    z_r = np.interp(d_r, np.sort(dist), np.sort(z))
    core_r = np.where(web.in_core(ra_r, dec_r, z_r))[0]
    out["random"] = cell_stats(web.xyz(ra_r, dec_r, d_r), core_r)
    for tag in ("redshift_space", "fog_suppressed"):
        out[tag]["vs_random"] = excess(out[tag], out["random"])
    return out


# ---------- 2. модельные процессы ----------
L, N_TARGET = 1.0, 60000


def core_of(P, margin=0.2):
    return np.where(np.all((P > margin) & (P < L - margin), axis=1))[0]


def poisson(rng, n=N_TARGET):
    return rng.random((n, 3)) * L


def thomas(rng, mu, sigma, field=0.0, n=N_TARGET):
    """Кластеры: центры пуассоновские, в каждом Poisson(mu) точек с гауссовым разбросом sigma; доля field — фон."""
    nc = int(n * (1 - field))
    k = int(nc / mu)
    C = rng.random((k, 3)) * L
    m = rng.poisson(mu, k)
    P = np.repeat(C, m, axis=0) + rng.normal(0, sigma, (m.sum(), 3))
    P = np.vstack([P % L, rng.random((int(n * field), 3)) * L])
    return P


def voronoi_model(rng, n_nuclei, f_node, f_edge, f_wall, sigma, n=N_TARGET):
    """Модель Вороного: скелет — разбиение по n_nuclei случайным ядрам (периодическое); точки в вершинах (узлы),
    на рёбрах (нити), на гранях (стенки) и в объёме, с гауссовым разбросом sigma."""
    S = rng.random((n_nuclei, 3)) * L
    shifts = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)]) * L
    S27 = (S[None] + shifts[:, None]).reshape(-1, 3)
    vor = Voronoi(S27)
    V = vor.vertices
    inbox = np.all((V >= 0) & (V < L), axis=1)
    nodes = V[inbox]
    edges, walls = [], []
    for rv in vor.ridge_vertices:
        if -1 in rv or len(rv) < 3:
            continue
        poly = V[rv]
        if not np.all((poly > -0.3 * L) & (poly < 1.3 * L)):
            continue
        c = poly.mean(0)
        if not np.all((c >= 0) & (c < L)):
            continue
        walls.append(poly)
        for a in range(len(rv)):
            edges.append((poly[a], poly[(a + 1) % len(rv)]))
    out = []
    nn = int(n * f_node)
    out.append(nodes[rng.integers(len(nodes), size=nn)])
    ne = int(n * f_edge)
    lens = np.array([np.linalg.norm(b - a) for a, b in edges])
    idx = rng.choice(len(edges), ne, p=lens / lens.sum())
    t = rng.random(ne)[:, None]
    A = np.array([edges[i][0] for i in idx]); B = np.array([edges[i][1] for i in idx])
    out.append(A + t * (B - A))
    nw = int(n * f_wall)
    areas = np.array([0.5 * np.linalg.norm(np.sum([np.cross(p[k], p[(k + 1) % len(p)]) for k in range(len(p))], axis=0)) for p in walls])
    idx = rng.choice(len(walls), nw, p=areas / areas.sum())
    W = []
    for i in idx:  # точка в случайном треугольнике веера
        p = walls[i]
        k = rng.integers(1, len(p) - 1)
        r1, r2 = rng.random(2)
        if r1 + r2 > 1:
            r1, r2 = 1 - r1, 1 - r2
        W.append(p[0] + r1 * (p[k] - p[0]) + r2 * (p[k + 1] - p[0]))
    out.append(np.array(W).reshape(-1, 3))
    P = np.vstack(out)
    P = P + rng.normal(0, sigma, P.shape)
    P = np.vstack([P, rng.random((n - len(P), 3)) * L])
    return P % L


def rsa(rng, phi=0.30, n=N_TARGET):
    """Случайная последовательная упаковка шаров (отталкивание) с долей заполнения phi."""
    r = (3 * phi / (4 * np.pi * n)) ** (1 / 3) * L
    from scipy.spatial import cKDTree
    P = []
    cand = rng.random((n * 8, 3)) * L
    tree_pts = np.empty((0, 3))
    batch = 4000
    for s in range(0, len(cand), batch):
        C = cand[s:s + batch]
        if len(tree_pts):
            d, _ = cKDTree(tree_pts, boxsize=L).query(C)
            C = C[d > 2 * r]
        acc = []
        for c in C:  # внутри пачки — жадно
            if acc and np.min(np.linalg.norm(((np.array(acc) - c + L / 2) % L) - L / 2, axis=1)) <= 2 * r:
                continue
            acc.append(c)
        if acc:
            tree_pts = np.vstack([tree_pts, acc])
        if len(tree_pts) >= n:
            break
    return tree_pts[:n]


def toy_tests():
    rng = np.random.default_rng(7)
    models = {
        "poisson": lambda: poisson(rng),
        "thomas_mu5_s0.004": lambda: thomas(rng, 5, 0.004),
        "thomas_mu20_s0.008_field0.3": lambda: thomas(rng, 20, 0.008, field=0.3),
        "voronoi_web": lambda: voronoi_model(rng, 60, 0.15, 0.45, 0.25, 0.006),
        "rsa_phi0.30": lambda: rsa(rng, 0.30),
    }
    out = {}
    for name, make in models.items():
        t = time.time()
        P = make()
        out[name] = cell_stats(P, core_of(P))
        print(f"  {name:28s} cells {out[name]['cells']:6d} F {out[name]['mean_F']:.2f}±{out[name]['sd_F']:.2f} sym {out[name]['sym']:.3f} sd(lnV) {out[name]['sd_log_volume']:.2f}  ({time.time() - t:.0f} s)")
    for name in out:
        out[name]["vs_poisson"] = excess(out[name], out["poisson"])
    return out


# ---------- 3. пороги по яркости и столкновения волокон ----------
def sdss_sample():
    raw = np.genfromtxt(HERE / "data" / "sdss_mgs.csv", delimiter=",", names=True, skip_header=1)
    ra, dec, z = raw["ra"], raw["dec"], raw["z"]
    m = raw["petroMag_r"] - raw["extinction_r"]
    M = m - 5 * np.log10(web.D(z) * (1 + z) * 1e5)
    ok = (z > web.Z_MIN) & (z < web.Z_MAX)
    return ra[ok], dec[ok], z[ok], M[ok]


def matched_random(n, seed):
    rng = np.random.default_rng(seed)
    u = rng.random(n)
    d_r = np.cbrt(web.D(web.Z_MIN) ** 3 + u * (web.D(web.Z_MAX) ** 3 - web.D(web.Z_MIN) ** 3))
    ra_r = rng.uniform(*web.RA, n)
    sd = np.sin(np.radians(web.DEC))
    dec_r = np.degrees(np.arcsin(rng.uniform(*sd, n)))
    P = web.xyz(ra_r, dec_r, d_r)
    return P, np.where(web.in_core(ra_r, dec_r, web.Zof(d_r)))[0]


def drop_close_pairs(ra, dec, theta_arcsec, seed=0):
    """Убрать по одной галактике из каждой пары ближе theta (как если бы столкновения волокон не восстанавливались)."""
    from scipy.spatial import cKDTree
    u = web.xyz(ra, dec, np.ones_like(ra))
    pairs = cKDTree(u).query_pairs(np.radians(theta_arcsec / 3600))
    rng = np.random.default_rng(seed)
    drop = set()
    for a, b in pairs:
        if a in drop or b in drop:
            continue
        drop.add(a if rng.random() < 0.5 else b)
    keep = np.ones(len(ra), bool)
    keep[list(drop)] = False
    return keep, len(pairs)


def lum_tests():
    ra, dec, z, M = sdss_sample()
    out = {}
    runs = [(-20.55, None), (-21.0, None), (-21.5, None), (-22.0, None), (-20.55, 55.0), (-20.55, 180.0)]
    for k, (mlim, theta) in enumerate(runs):
        sel = M < mlim
        r, d, zz = ra[sel], dec[sel], z[sel]
        tag = f"M<{mlim}" + (f"_drop{int(theta)}arcsec" if theta else "")
        extra = {}
        if theta:
            keep, npairs = drop_close_pairs(r, d, theta)
            extra = {"pairs": npairs, "dropped": int((~keep).sum())}
            r, d, zz = r[keep], d[keep], zz[keep]
        t = time.time()
        core = np.where(web.in_core(r, d, zz))[0]
        g = cell_stats(web.xyz(r, d, web.D(zz)), core)
        Pr, core_r = matched_random(len(r), 100 + k)
        rnd = cell_stats(Pr, core_r)
        g["vs_random"] = excess(g, rnd)
        out[tag] = {"n": int(len(r)), **extra, "galaxies": g, "random": rnd}
        e = g["vs_random"]
        print(f"  {tag:26s} n {len(r):6d} cells {g['cells']:6d}  F {g['mean_F']:.2f}±{g['sd_F']:.2f}  sd(lnV) {g['sd_log_volume']:.2f}"
              f"  excess sym {e['excess_sym']:+.4f} ± {e['err']:.4f}  ({time.time() - t:.0f} s)", flush=True)
    return out


if __name__ == "__main__":
    what = sys.argv[1:] or ["fog", "toy"]
    path = HERE / "data" / "robustness.json"
    res = json.loads(path.read_text()) if path.exists() else {}
    if "fog" in what:
        res["fog"] = fog_test()
    if "toy" in what:
        res["toy"] = toy_tests()
    if "lum" in what:  # отдельный файл, чтобы не мешать параллельному запуску fog/toy
        lp = HERE / "data" / "robustness_lum.json"
        lp.write_text(json.dumps(lum_tests(), indent=1))
        sys.exit(0)
    path.write_text(json.dumps(res, indent=1))
    for grp in ("fog", "toy"):
        for k, v in res.get(grp, {}).items():
            for key in ("vs_random", "vs_poisson"):
                if isinstance(v, dict) and key in v:
                    e = v[key]
                    print(f"{grp:4s} {k:28s} excess sym at fixed F: {e['excess_sym']:+.4f} ± {e['err']:.4f}")
