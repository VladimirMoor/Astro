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
4. env: где дефицит — терции по объёму среди ячеек с тем же F (и то же для модели Томаса против Пуассона).
5. lop: перекос ячеек — смещение точки от центра масс ячейки; сравнение при одинаковых F и перекосе.
6. lognormal: логнормальные моки с ΛCDM-спектром (CAMB, космология Uchuu/Planck) и линейным смещением b в
   периодическом кубе с плотностью SDSS; положения в реальном пространстве, с линейными скоростями (Кайзер)
   и с добавочной дисперсией скоростей (пальцы Бога); эталон — пуассоновские точки в том же кубе.
Выход: data/robustness.json (1, 2), data/robustness_lum.json (3), data/robustness_env.json (4), data/robustness_lop.json (5),
data/robustness_lognormal.json (6).
7. um: N-body мок — UniverseMachine DR1 на Bolshoi-Planck (Behroozi et al. 2019), снимок a = 0.933967 (z = 0.071),
   галактики с наибольшей звёздной массой до плотности SDSS; реальное пространство и красные смещения по трём осям.
   Файл (1.6 ГБ, не в git): https://halos.as.arizona.edu/UniverseMachine/DR1/SFR/sfr_catalog_0.933967.bin → data/um/.
   Выход: data/robustness_um.json.
Запуск: python robustness.py [fog] [toy] | lum | env | lop | lognormal [fine] | um [sat|fof|pooled] | groups [dilution|pooled] | lumcmp | shape
(8: одна галактика на группу Tempel; um sat — то же для мока: без спутников против прореживания)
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
def tempel_sample(groups=False):
    rows = []
    for f in sorted((HERE / "data" / "tempel").glob("t_*.tsv")):
        for line in f.read_text().splitlines():
            if not line or line[0] in "#-" or not line.strip()[0].isdigit():
                continue
            p = line.split("\t")
            try:
                rows.append([float(p[k]) for k in (3, 4, 5, 6, 7, 8, 9, 1)])
            except ValueError:
                continue
    a = np.array(rows)
    z, dist, distc, ra, dec, Mr, mr, gid = a.T
    # объёмно-ограниченная выборка: предел по абсолютной величине — самые слабые галактики, ещё видимые при z = 0.1
    edge = (z > 0.095) & (z < 0.10)
    M_lim = float(np.percentile(Mr[edge], 99.0))
    keep = (Mr < M_lim) & (z > web.Z_MIN) & (z < web.Z_MAX)
    print(f"Tempel: {len(a)} galaxies, volume-limited M_r < {M_lim:.2f}: {keep.sum()}")
    if groups:
        return ra[keep], dec[keep], z[keep], dist[keep], distc[keep], Mr[keep], gid[keep].astype(np.int64)
    return ra[keep], dec[keep], z[keep], dist[keep], distc[keep], M_lim


def group_dilution(g, seeds=range(20, 26)):
    """Разброс избытка между реализациями случайного прореживания до числа «одна на группу» (эталоны — те же случайные точки)."""
    ra, dec, z, dist, distc, Mr, gid = tempel_sample(groups=True)
    n = g["n_one"]
    P_r, core_r = random_like(dist, z, n, 10 + n % 7)
    ref = cell_stats(P_r, core_r)
    res = {"distcor": [], "dist": []}
    for sd in seeds:
        idx = np.sort(np.random.default_rng(sd).choice(len(ra), n, replace=False))
        core = np.where(web.in_core(ra[idx], dec[idx], z[idx]))[0]
        for tag, d in (("distcor", distc), ("dist", dist)):
            e = excess(cell_stats(web.xyz(ra[idx], dec[idx], d[idx]), core), ref)["excess_sym"]
            res[tag].append(e)
            print(f"  dilution seed {sd} {tag:8s} excess {100 * e:+.2f} pp", flush=True)
    for tag in res:
        v = np.array(res[tag])
        print(f"  {tag}: mean {100 * v.mean():+.2f}, sd {100 * v.std(ddof=1):.2f} pp; one per group {100 * g['runs'][f'one_per_group_{tag}']['vs_random']['excess_sym']:+.2f}")
    return res


def pooled_ref(refs):
    """Объединение нескольких эталонов: суммы по числу граней."""
    out = {"byF": {}}
    for f in FS:
        rs = [r["byF"][f] for r in refs if f in r["byF"]]
        if rs:
            n = sum(b["n"] for b in rs)
            out["byF"][f] = {"n": n, "sym": sum(b["n"] * b["sym"] for b in rs) / n}
    return out


def group_pooled(n_ref_seeds=4, dil_seeds=range(20, 26)):
    """Повтор теста групп SDSS с объединёнными эталонами (по n_ref_seeds реализаций случайных точек на каждый размер):
    шум эталона общий для всех прореживаний и не виден в их разбросе."""
    ra, dec, z, dist, distc, Mr, gid = tempel_sample(groups=True)
    iso = gid == 0
    gid[iso] = -1 - np.arange(iso.sum())
    order = np.lexsort((Mr, gid))
    first = np.ones(len(order), bool)
    first[1:] = gid[order][1:] != gid[order][:-1]
    one = np.sort(order[first])
    refs = {}
    for n in (len(ra), len(one)):
        rr = []
        for k in range(n_ref_seeds):
            P_r, core_r = random_like(dist, z, n, 1000 + 17 * k + n % 5)
            rr.append(cell_stats(P_r, core_r))
            print(f"  ref N {n} seed {k}: sym {rr[-1]['sym']:.4f}", flush=True)
        refs[n] = pooled_ref(rr)
    sel = {"all": np.arange(len(ra)), "one_per_group": one}
    for sd in dil_seeds:
        sel[f"dilution{sd}"] = np.sort(np.random.default_rng(sd).choice(len(ra), len(one), replace=False))
    out = {"n_ref_seeds": n_ref_seeds, "runs": {}}
    for name, idx in sel.items():
        core = np.where(web.in_core(ra[idx], dec[idx], z[idx]))[0]
        for tag, d in (("distcor", distc), ("dist", dist)):
            r = cell_stats(web.xyz(ra[idx], dec[idx], d[idx]), core)
            r["vs_random"] = excess(r, refs[len(idx)])
            out["runs"][f"{name}_{tag}"] = r
            print(f"  {name:14s} {tag:8s} excess {100 * r['vs_random']['excess_sym']:+.2f} ± {100 * r['vs_random']['err']:.2f} pp", flush=True)
    for tag in ("distcor", "dist"):
        v = np.array([out["runs"][f"dilution{sd}_{tag}"]["vs_random"]["excess_sym"] for sd in dil_seeds])
        out[f"dilution_{tag}"] = {"mean": float(v.mean()), "sd": float(v.std(ddof=1))}
        print(f"  {tag}: all {100 * out['runs'][f'all_{tag}']['vs_random']['excess_sym']:+.2f}, one per group {100 * out['runs'][f'one_per_group_{tag}']['vs_random']['excess_sym']:+.2f}, dilution {100 * v.mean():+.2f} (sd {100 * v.std(ddof=1):.2f})")
    return out


def random_like(dist, z, n, seed):
    """Случайные точки в области SDSS с распределением по расстоянию как у однородной выборки."""
    rng = np.random.default_rng(seed)
    d0, d1 = dist.min(), dist.max()
    d_r = np.cbrt(d0 ** 3 + rng.random(n) * (d1 ** 3 - d0 ** 3))
    ra_r = rng.uniform(*web.RA, n)
    dec_r = np.degrees(np.arcsin(rng.uniform(*np.sin(np.radians(web.DEC)), n)))
    z_r = np.interp(d_r, np.sort(dist), np.sort(z))
    return web.xyz(ra_r, dec_r, d_r), np.where(web.in_core(ra_r, dec_r, z_r))[0]


def group_tests():
    """Группы: одна (самая яркая) галактика на группу против всех галактик и против случайного прореживания до того же числа."""
    ra, dec, z, dist, distc, Mr, gid = tempel_sample(groups=True)
    iso = gid == 0  # GroupID = 0 — одиночная галактика: каждой свой номер
    gid[iso] = -1 - np.arange(iso.sum())
    order = np.lexsort((Mr, gid))  # внутри группы — по яркости
    first = np.ones(len(order), bool)
    first[1:] = gid[order][1:] != gid[order][:-1]
    one = np.sort(order[first])
    mult = np.bincount(np.unique(gid, return_inverse=True)[1])
    print(f"  {len(ra)} galaxies in {len(mult)} groups; one per group: {len(one)}; in groups of >=2 (volume-limited): {np.sum(mult[mult >= 2])}")
    rng = np.random.default_rng(3)
    dil = np.sort(rng.choice(len(ra), len(one), replace=False))
    sel = {"all": np.arange(len(ra)), "one_per_group": one, "random_dilution": dil}
    out = {"n_all": int(len(ra)), "n_one": int(len(one)), "runs": {}}
    refs = {}
    for n_ref in sorted({len(ra), len(one)}):
        P_r, core_r = random_like(dist, z, n_ref, 10 + n_ref % 7)
        refs[n_ref] = cell_stats(P_r, core_r)
    for name, idx in sel.items():
        for tag, d in (("distcor", distc), ("dist", dist)):
            t = time.time()
            core = np.where(web.in_core(ra[idx], dec[idx], z[idx]))[0]
            r = cell_stats(web.xyz(ra[idx], dec[idx], d[idx]), core)
            r["vs_random"] = excess(r, refs[len(idx)])
            out["runs"][f"{name}_{tag}"] = r
            e = r["vs_random"]
            print(f"  {name:16s} {tag:8s} N {len(idx):6d} cells {r['cells']:6d} sd(lnV) {r['sd_log_volume']:.2f} excess {100 * e['excess_sym']:+.2f} ± {100 * e['err']:.2f} pp  ({time.time() - t:.0f} s)", flush=True)
    return out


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


# ---------- 4. где дефицит: симметрия в зависимости от размера ячейки ----------
def cell_shape(h):
    """Отношение малой оси к большой (sqrt λmin/λmax тензора второго момента) и средней к большой для выпуклого многогранника."""
    X = h.points[h.simplices]
    ref = h.points[h.vertices].mean(0)
    A, B, C = X[:, 0] - ref, X[:, 1] - ref, X[:, 2] - ref
    w = np.abs(np.einsum("ij,ij->i", A, np.cross(B, C))) / 6
    V = w.sum()
    cen = ((A + B + C) / 4 * w[:, None]).sum(0) / V
    S = A + B + C
    M = np.einsum("t,tij->ij", w / 20, np.einsum("ti,tj->tij", A, A) + np.einsum("ti,tj->tij", B, B)
                  + np.einsum("ti,tj->tij", C, C) + np.einsum("ti,tj->tij", S, S))
    lam = np.sort(np.linalg.eigvalsh(M / V - np.outer(cen, cen)))
    return float(np.sqrt(lam[0] / lam[2])), float(np.sqrt(lam[1] / lam[2]))


def matched_excess(Xg, Sg, Fg, Xr, Sr, Fr, nb=5):
    """Избыток симметрии при одинаковых F и одинаковом значении признака X (бины по квантилям случайных)."""
    edges = np.quantile(Xr, np.linspace(0, 1, nb + 1))
    edges[0], edges[-1] = -np.inf, np.inf
    bins, tn = [], [0.0, 0.0, 0.0]
    for k in range(nb):
        mg = (Xg >= edges[k]) & (Xg < edges[k + 1]); mr = (Xr >= edges[k]) & (Xr < edges[k + 1])
        num = var = n = 0.0
        for f in FS:
            a, b = Sg[mg & (Fg == f)], Sr[mr & (Fr == f)]
            if len(a) < 20 or len(b) < 20:
                continue
            p0 = b.mean()
            num += len(a) * (a.mean() - p0); var += len(a) * p0 * (1 - p0) + len(a) ** 2 * p0 * (1 - p0) / len(b); n += len(a)
        bins.append({"lo": float(edges[k]), "hi": float(edges[k + 1]), "frac_g": float(mg.mean()), "sym_r": float(Sr[mr].mean()),
                     "excess_sym": num / max(n, 1), "err": float(np.sqrt(var)) / max(n, 1), "cells": int(n)})
        tn[0] += num; tn[1] += var; tn[2] += n
    return {"bins": bins, "matched": {"excess_sym": tn[0] / tn[2], "err": float(np.sqrt(tn[1])) / tn[2]}}


def shape_tests(n_core=40000, pad=50.0):
    """Вытянутость ячеек (нити, стенки): если дефицит от неё, то при тех же F и форме он исчезает.
    SDSS (z-пространство, web.py-выборка против случайных) и мок UM (реальное и z-пространство против Пуассона)."""
    out = {}
    def run(tag, Pg, cg, Pr, cr):
        sg, sr = [], []
        Fg, Sg, _ = cell_table(Pg, cg, shape=sg)
        Fr, Sr, _ = cell_table(Pr, cr, shape=sr)
        sg, sr = np.array(sg), np.array(sr)
        raw = matched_excess(np.zeros(len(Fg)), Sg, Fg, np.zeros(len(Fr)), Sr, Fr, nb=1)["matched"]
        m = matched_excess(sg[:, 0], Sg, Fg, sr[:, 0], Sr, Fr)
        # симметрия случайных ячеек в зависимости от формы при том же F
        out[tag] = {"raw": raw, "by_c_over_a": m, "median_c_over_a": {"g": float(np.median(sg[:, 0])), "r": float(np.median(sr[:, 0]))},
                    "median_b_over_a": {"g": float(np.median(sg[:, 1])), "r": float(np.median(sr[:, 1]))}}
        print(f"  {tag}: median c/a {np.median(sg[:, 0]):.3f} vs {np.median(sr[:, 0]):.3f}; raw {100 * raw['excess_sym']:+.2f} ± {100 * raw['err']:.2f}; matched in F and c/a {100 * m['matched']['excess_sym']:+.2f} ± {100 * m['matched']['err']:.2f} pp", flush=True)
        for b in m["bins"]:
            print(f"     c/a {b['lo']:.2f}..{b['hi']:.2f}: galaxies {100 * b['frac_g']:.0f}%, random sym {b['sym_r']:.3f}, excess {100 * b['excess_sym']:+.2f} ± {100 * b['err']:.2f}", flush=True)
    ra, dec, z, M = sdss_sample()
    sel = M < -20.55
    r, d, zz = ra[sel], dec[sel], z[sel]
    Pr, cr = matched_random(len(r), 100)
    run("sdss_zspace", web.xyz(r, d, web.D(zz)), np.where(web.in_core(r, d, zz))[0], Pr, cr)
    nbar, _ = sdss_density()
    X, dS, L_box, info = um_galaxies(nbar)
    Z = X.copy(); Z[:, 2] = (Z[:, 2] + dS[:, 2]) % L_box
    rng = np.random.default_rng(21)
    Q = rng.random((rng.poisson(nbar * L_box ** 3), 3)) * L_box
    cq = np.sort(rng.choice(len(Q), n_core, replace=False))
    core = np.sort(np.random.default_rng(5).choice(len(X), n_core, replace=False))
    QP = periodic_pad(Q, L_box, pad)
    run("um_real", periodic_pad(X, L_box, pad), core, QP, cq)
    run("um_zspace", periodic_pad(Z, L_box, pad), core, QP, cq)
    return out


def cell_table(P, core, lopsided=None, shape=None):
    """По ячейке: F, симметрична ли, ln объёма (только разрешённые ячейки с конечным объёмом)."""
    G = face_graphs_from_delaunay(P, set(np.asarray(core).tolist()))
    keys = list(G.keys())
    cls = classify(G)
    vor = Voronoi(P)
    F, S, LV = [], [], []
    for i, c in zip(keys, cls):
        reg = vor.regions[vor.point_region[i]]
        if not c or -1 in reg or not reg:
            continue
        h = ConvexHull(vor.vertices[reg])
        F.append(c["F"]); S.append(c["sym"] > 1); LV.append(np.log(h.volume))
        if lopsided is not None:  # смещение точки от центра масс ячейки в единицах V^(1/3)
            X = h.points[h.simplices]
            ref = h.points[h.vertices].mean(0)
            w = np.abs(np.einsum("ij,ij->i", X[:, 0] - ref, np.cross(X[:, 1] - ref, X[:, 2] - ref))) / 6
            cen = ((X.sum(1) + ref) / 4 * w[:, None]).sum(0) / w.sum()
            lopsided.append(np.linalg.norm(P[i] - cen) / h.volume ** (1 / 3))
        if shape is not None:
            shape.append(cell_shape(h))
    return np.array(F), np.array(S), np.array(LV)


def env_tests():
    """Ячейки галактик делятся на три группы по объёму относительно ячеек с тем же F (малые — скопления,
    большие — пустоты); для каждой — избыток симметрии над случайными точками при том же F. То же деление
    у самих случайных точек показывает, насколько симметрия зависит от размера и без скучивания."""
    ra, dec, z, M = sdss_sample()
    sel = M < -20.55
    r, d, zz = ra[sel], dec[sel], z[sel]
    core = np.where(web.in_core(r, d, zz))[0]
    Pr, core_r = matched_random(len(r), 100)
    out = env_split(cell_table(web.xyz(r, d, web.D(zz)), core), cell_table(Pr, core_r))
    # то же для модельного кластерного процесса против пуассоновского
    rng = np.random.default_rng(7)
    Pp = poisson(rng); Pt = thomas(rng, 5, 0.004)
    toy = env_split(cell_table(Pt, core_of(Pt)), cell_table(Pp, core_of(Pp)))
    out["toy_thomas"] = {k: v for k, v in toy.items() if not k.startswith("abs_")}
    for k, v in out["toy_thomas"].items():
        print(f"  toy {k:32s} excess {100 * v['excess_sym']:+.2f} ± {100 * v['err']:.2f} pp  cells {v['cells']}", flush=True)
    return out


def env_split(gal, rnd):
    (Fg, Sg, Vg), (Fr, Sr, Vr) = gal, rnd
    Vmean = np.log(np.exp(Vg).mean())

    def tercile(F, V):
        t = np.zeros(len(F), int)
        for f in np.unique(F):
            m = F == f
            if m.sum() < 9:
                t[m] = -1
                continue
            q = np.quantile(V[m], [1 / 3, 2 / 3])
            t[m] = np.digitize(V[m], q)
        return t
    tg, tr = tercile(Fg, Vg), tercile(Fr, Vr)

    def exc(Fa, Sa, Fb, Sb):
        num = var = tot = 0.0
        for f in range(8, 21):
            a, b = Sa[Fa == f], Sb[Fb == f]
            if len(a) < 30 or len(b) < 30:
                continue
            p0 = b.mean()
            num += len(a) * (a.mean() - p0)
            var += len(a) * p0 * (1 - p0) + len(a) ** 2 * p0 * (1 - p0) / len(b)
            tot += len(a)
        return {"excess_sym": num / tot, "err": float(np.sqrt(var)) / tot, "cells": int(tot)}
    out = {"all": exc(Fg, Sg, Fr, Sr)}
    names = ["small", "middle", "large"]
    for k, nm in enumerate(names):
        out["galaxies_" + nm] = exc(Fg[tg == k], Sg[tg == k], Fr, Sr)
        out["galaxies_" + nm]["median_lnV_rel"] = float(np.median(Vg[tg == k]) - Vmean)
        out["random_" + nm] = exc(Fr[tr == k], Sr[tr == k], Fr, Sr)
        out["galaxies_" + nm + "_vs_random_" + nm] = exc(Fg[tg == k], Sg[tg == k], Fr[tr == k], Sr[tr == k])
    # абсолютные окна по объёму (а не терции внутри F): плотные области и пустоты
    for nm, lo, hi in (("dense", -9, -1.0), ("mid", -1.0, 0.5), ("void", 0.5, 9)):
        m = (Vg - Vmean >= lo) & (Vg - Vmean < hi)
        out["abs_" + nm] = exc(Fg[m], Sg[m], Fr, Sr)
        out["abs_" + nm]["frac"] = float(m.mean())
        out["abs_" + nm]["mean_F"] = float(Fg[m].mean())
    for k, v in out.items():
        print(f"  {k:36s} excess {100 * v['excess_sym']:+.2f} ± {100 * v['err']:.2f} pp  cells {v['cells']}", flush=True)
    return out


def lop_tests():
    """Перекос ячеек: смещение галактики от центра масс её ячейки (в единицах V^(1/3)). Если дефицит симметрии
    вызван перекосом от градиентов плотности, то при одинаковом перекосе галактики не отличаются от случайных."""
    ra, dec, z, M = sdss_sample()
    sel = M < -20.55
    r, d, zz = ra[sel], dec[sel], z[sel]
    core = np.where(web.in_core(r, d, zz))[0]
    og, orr = [], []
    Fg, Sg, Vg = cell_table(web.xyz(r, d, web.D(zz)), core, og)
    Pr, core_r = matched_random(len(r), 100)
    Fr, Sr, Vr = cell_table(Pr, core_r, orr)
    og, orr = np.array(og), np.array(orr)
    edges = np.quantile(orr, [0, .2, .4, .6, .8, 1.0])
    edges[0], edges[-1] = 0, 9
    out = {"median_offset": {"galaxies": float(np.median(og)), "random": float(np.median(orr))},
           "quantiles_galaxies": np.quantile(og, [.1, .25, .5, .75, .9]).tolist(),
           "quantiles_random": np.quantile(orr, [.1, .25, .5, .75, .9]).tolist(), "bins": []}
    tot_num = tot_var = tot_n = 0.0
    for k in range(5):
        mg = (og >= edges[k]) & (og < edges[k + 1]); mr = (orr >= edges[k]) & (orr < edges[k + 1])
        num = var = n = 0.0
        for f in range(8, 21):
            a, b = Sg[mg & (Fg == f)], Sr[mr & (Fr == f)]
            if len(a) < 20 or len(b) < 20:
                continue
            p0 = b.mean()
            num += len(a) * (a.mean() - p0); var += len(a) * p0 * (1 - p0) + len(a) ** 2 * p0 * (1 - p0) / len(b); n += len(a)
        out["bins"].append({"offset": [float(edges[k]), float(edges[k + 1])], "frac_galaxies": float(mg.mean()),
                            "sym_random": float(Sr[mr].mean()), "sym_galaxies": float(Sg[mg].mean()),
                            "excess_sym": num / n, "err": float(np.sqrt(var)) / n, "cells": int(n)})
        tot_num += num; tot_var += var; tot_n += n
    out["matched"] = {"excess_sym": tot_num / tot_n, "err": float(np.sqrt(tot_var)) / tot_n}
    print("  median offset galaxies %.3f random %.3f" % (out["median_offset"]["galaxies"], out["median_offset"]["random"]))
    for b in out["bins"]:
        print(f"  offset {b['offset'][0]:.3f}-{b['offset'][1]:.3f}: galaxies {100 * b['frac_galaxies']:.0f}%  excess {100 * b['excess_sym']:+.2f} ± {100 * b['err']:.2f} pp")
    print(f"  matched in F and offset: {100 * out['matched']['excess_sym']:+.2f} ± {100 * out['matched']['err']:.2f} pp")
    return out


# ---------- 6. логнормальные моки ----------
PK_URL = "https://www.skiesanduniverses.org/resources/camb_uchuu_matterpower_z0.dat"
H_UCHUU, OM_UCHUU = 0.6774, 0.3089
Z_EFF = 0.066


def sdss_density():
    """Плотность объёмно-ограниченной выборки web.py, галактик на Мпк^3 (H0 = 70)."""
    ra, dec, z, M = sdss_sample()
    M_lim = web.M_LIM_APP - 5 * np.log10(web.D(web.Z_MAX) * (1 + web.Z_MAX) * 1e5)
    n = int(np.sum(M < M_lim))
    om = np.radians(web.RA[1] - web.RA[0]) * (np.sin(np.radians(web.DEC[1])) - np.sin(np.radians(web.DEC[0])))
    return n / (om / 3 * (web.D(web.Z_MAX) ** 3 - web.D(web.Z_MIN) ** 3)), n


def growth(z, om=OM_UCHUU):
    """Линейный рост D(z)/D(0) и f(z) ≈ Ωm(z)^0.55."""
    from scipy.integrate import quad
    E = lambda a: np.sqrt(om / a ** 3 + 1 - om)  # noqa: E731
    Dg = lambda a: 2.5 * om * E(a) * quad(lambda x: 1 / (x * E(x)) ** 3, 0, a)[0]  # noqa: E731
    a = 1 / (1 + z)
    omz = om / a ** 3 / E(a) ** 2
    return Dg(a) / Dg(1.0), omz ** 0.55


def matter_pk():
    path = HERE / "data" / "camb_uchuu_matterpower_z0.dat"
    if not path.exists():
        import urllib.request
        urllib.request.urlretrieve(PK_URL, path)
    k, P = np.loadtxt(path, unpack=True)
    h = H_UCHUU  # из h/Мпк и (Мпк/h)^3 в 1/Мпк и Мпк^3, как у web.py
    return lambda q: np.exp(np.interp(np.log(np.maximum(q, 1e-8)), np.log(k * h), np.log(P / h ** 3)))


def lognormal_mock(rng, nbar, bias, L_box=420.0, Ng=256, sigma_v=0.0):
    """Логнормальный мок: поле exp(G) с корреляционной функцией b²ξ_lin(z), пуассоновская выборка,
    смещения вдоль оси z на f·ψ_z (линейная теория, те же фазы) и гауссов разброс sigma_v (км/с).
    Возвращает (реальные, кайзеровские, кайзер + дисперсия) положения в Мпк."""
    pk = matter_pk()
    Dz, f = growth(Z_EFF)
    V, N3 = L_box ** 3, Ng ** 3
    kx = 2 * np.pi * np.fft.fftfreq(Ng, L_box / Ng)
    kz = 2 * np.pi * np.fft.rfftfreq(Ng, L_box / Ng)
    KX, KY, KZ = np.meshgrid(kx, kx, kz, indexing="ij")
    K = np.sqrt(KX ** 2 + KY ** 2 + KZ ** 2)
    del KX, KY
    Pm = pk(K) * Dz ** 2
    Pm[0, 0, 0] = 0.0
    xi = np.fft.irfftn(bias ** 2 * Pm, s=(Ng,) * 3, axes=(0, 1, 2)) * N3 / V
    PG = np.fft.rfftn(np.log1p(np.maximum(xi, -0.999))).real * V / N3
    del xi
    PG = np.maximum(PG, 0.0)
    PG[0, 0, 0] = 0.0
    W = np.fft.rfftn(rng.standard_normal((Ng,) * 3))
    G = np.fft.irfftn(W * np.sqrt(PG * N3 / V), s=(Ng,) * 3, axes=(0, 1, 2))
    # линейное поле вещества с теми же фазами: δ_m(k) = G(k)·sqrt(P_m/P_G)
    amp = np.where(PG > 0, np.sqrt(Pm * N3 / V), 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        psi_k = np.where(K > 0, 1j * KZ / K ** 2, 0.0) * W * amp
    psi = np.fft.irfftn(psi_k, s=(Ng,) * 3, axes=(0, 1, 2))
    del psi_k, W, amp, PG, Pm, K, KZ
    rho = np.exp(G - G.var() / 2)
    cnt = rng.poisson(rho * nbar * V / N3)
    idx = np.repeat(np.arange(N3), cnt.ravel())
    ijk = np.stack(np.unravel_index(idx, (Ng,) * 3), axis=1)
    X = (ijk + rng.random(ijk.shape)) * (L_box / Ng)
    dz = f * psi.ravel()[idx]
    Xk = X.copy()
    Xk[:, 2] = (Xk[:, 2] + dz) % L_box
    Xf = Xk.copy()
    Xf[:, 2] = (Xf[:, 2] + rng.normal(0, sigma_v / web.H0, len(X))) % L_box
    return X, Xk, Xf, {"growth": Dz, "f": f, "sigma_G": float(G.std()), "n": len(X)}


def periodic_pad(X, L_box, pad):
    """Точки куба плюс периодические копии в слое pad; ядро — индексы исходных точек."""
    parts = [X]
    for s in np.array(np.meshgrid([-1, 0, 1], [-1, 0, 1], [-1, 0, 1])).T.reshape(-1, 3):
        if not s.any():
            continue
        Y = X + s * L_box
        m = np.all((Y > -pad) & (Y < L_box + pad), axis=1)
        parts.append(Y[m])
    return np.vstack(parts)


def lognormal_tests(seeds=(1, 2), n_core=50000, L_box=420.0, Ng=256, pad=50.0, variants=((1.2, 300.0), (1.6, 300.0))):
    nbar, n_gal = sdss_density()
    print(f"  SDSS: {n_gal} galaxies, nbar {nbar:.5f} /Mpc^3, mean separation {nbar ** (-1 / 3):.2f} Mpc")
    out = {"nbar": nbar, "L_box": L_box, "grid_cell": L_box / Ng, "n_core": n_core, "runs": {}}
    for seed in seeds:
        rng = np.random.default_rng(100 + seed)
        n_pois = rng.poisson(nbar * L_box ** 3)
        sets = {"poisson": rng.random((n_pois, 3)) * L_box}
        for b, sv in variants:
            X, Xk, Xf, info = lognormal_mock(rng, nbar, b, L_box=L_box, Ng=Ng, sigma_v=sv)
            out.setdefault("info", {})[f"b{b}_seed{seed}"] = info
            sets[f"b{b}_real"], sets[f"b{b}_kaiser"], sets[f"b{b}_kaiser_fog{sv:.0f}"] = X, Xk, Xf
        for name, X in sets.items():
            t = time.time()
            core = np.sort(np.random.default_rng(seed).choice(len(X), min(n_core, len(X)), replace=False))
            r = cell_stats(periodic_pad(X, L_box, pad), core)
            out["runs"][f"{name}_seed{seed}"] = r
            print(f"  seed {seed} {name:22s} N {len(X):6d} cells {r['cells']:6d} F {r['mean_F']:.2f}±{r['sd_F']:.2f} sym {r['sym']:.3f} sd(lnV) {r['sd_log_volume']:.2f}  ({time.time() - t:.0f} s)", flush=True)
    # избыток относительно пуассона того же зерна; затем сводка по зёрнам (обратные веса)
    summ = {}
    for key, r in out["runs"].items():
        name, seed = key.rsplit("_seed", 1)
        if name == "poisson":
            continue
        e = excess(r, out["runs"][f"poisson_seed{seed}"])
        r["vs_poisson"] = e
        summ.setdefault(name, []).append((e["excess_sym"], e["err"], r["sd_log_volume"], r["mean_F"]))
    out["summary"] = {}
    for name, v in summ.items():
        v = np.array(v)
        w = 1 / v[:, 1] ** 2
        out["summary"][name] = {"excess_sym": float(np.sum(w * v[:, 0]) / w.sum()), "err": float(w.sum() ** -0.5),
                                "sd_log_volume": float(v[:, 2].mean()), "mean_F": float(v[:, 3].mean()),
                                "per_seed": v[:, 0].tolist()}
        s = out["summary"][name]
        print(f"  {name:22s} excess {100 * s['excess_sym']:+.2f} ± {100 * s['err']:.2f} pp  (seeds {', '.join(f'{100 * x:+.2f}' for x in s['per_seed'])})  sd(lnV) {s['sd_log_volume']:.2f}  F {s['mean_F']:.2f}")
    return out


# ---------- 7. N-body мок UniverseMachine ----------
UM_FILE = HERE / "data" / "um" / "sfr_catalog_0.933967.bin"
UM_A, UM_H, UM_OM, UM_BOX = 0.933967, 0.678, 0.307, 250.0  # Bolshoi-Planck; бокс в Мпк/h
UM_DTYPE = np.dtype([("id", "i8"), ("descid", "i8"), ("upid", "i8"), ("flags", "i4"), ("uparent_dist", "f4"),
                     ("pos", "f4", (6,)), ("vmp", "f4"), ("lvmp", "f4"), ("mp", "f4"), ("m", "f4"), ("v", "f4"),
                     ("r", "f4"), ("rank1", "f4"), ("rank2", "f4"), ("ra", "f4"), ("rarank", "f4"), ("A_UV", "f4"),
                     ("sm", "f4"), ("icl", "f4"), ("sfr", "f4"), ("obs_sm", "f4"), ("obs_sfr", "f4"), ("obs_uv", "f4"),
                     ("empty", "f4")], align=True)


def um_galaxies(nbar, key="obs_sm", with_sat=False):
    """Галактики UniverseMachine с наибольшей звёздной массой до плотности nbar (Мпк^-3).
    Положения в Мпк, смещения в пространство красных смещений по каждой оси (Мпк), доля спутников."""
    h = np.memmap(UM_FILE, dtype=UM_DTYPE, mode="r")
    L_box = UM_BOX / UM_H
    n = int(round(nbar * L_box ** 3))
    sm = np.asarray(h[key])
    sel = np.argpartition(-sm, n)[:n]
    pos = np.asarray(h["pos"][sel], dtype=np.float64)
    X = (pos[:, :3] / UM_H) % L_box
    Hz = 100 * UM_H * np.sqrt(UM_OM / UM_A ** 3 + 1 - UM_OM)
    dS = pos[:, 3:] / (UM_A * Hz)  # физическая пекулярная скорость → сопутствующее смещение, Мпк
    info = {"n": n, "L_box_Mpc": L_box, "log_sm_min": float(np.log10(sm[sel].min())),
            "sat_frac": float(np.mean(np.asarray(h["upid"][sel]) != -1))}
    if with_sat:
        return X, dS, L_box, info, np.asarray(h["upid"][sel]) != -1
    return X, dS, L_box, info


def um_tests(n_core=50000, pad=50.0):
    nbar, _ = sdss_density()
    out = {"nbar": nbar, "runs": {}}
    rng = np.random.default_rng(11)
    sets = {}
    for key in ("obs_sm", "sm"):
        X, dS, L_box, info = um_galaxies(nbar, key)
        out[f"info_{key}"] = info
        print(f"  {key}: {info}", flush=True)
        sets[f"{key}_real"] = X
        if key == "obs_sm":
            for ax in range(3):
                Y = X.copy()
                Y[:, ax] = (Y[:, ax] + dS[:, ax]) % L_box
                sets[f"{key}_zspace_{'xyz'[ax]}"] = Y
    sets["poisson"] = rng.random((rng.poisson(nbar * L_box ** 3), 3)) * L_box
    for name, X in sets.items():
        t = time.time()
        core = np.sort(np.random.default_rng(5).choice(len(X), min(n_core, len(X)), replace=False))
        r = cell_stats(periodic_pad(X, L_box, pad), core)
        out["runs"][name] = r
        print(f"  {name:18s} N {len(X):6d} cells {r['cells']:6d} F {r['mean_F']:.2f}±{r['sd_F']:.2f} sym {r['sym']:.3f} sd(lnV) {r['sd_log_volume']:.2f}  ({time.time() - t:.0f} s)", flush=True)
    for name, r in out["runs"].items():
        if name != "poisson":
            r["vs_poisson"] = excess(r, out["runs"]["poisson"])
            print(f"  {name:18s} excess {100 * r['vs_poisson']['excess_sym']:+.2f} ± {100 * r['vs_poisson']['err']:.2f} pp")
    z = [out["runs"][f"obs_sm_zspace_{a}"]["vs_poisson"] for a in "xyz"]
    out["zspace_mean"] = {"excess_sym": float(np.mean([e["excess_sym"] for e in z])),
                          "err": float(np.mean([e["err"] for e in z]))}  # оси не независимы: ошибка одной оси
    print(f"  z-space mean of 3 axes: {100 * out['zspace_mean']['excess_sym']:+.2f} ± {100 * out['zspace_mean']['err']:.2f} pp")
    return out


def um_sat_tests(n_core=50000, pad=50.0, seeds=(1, 2, 3)):
    """Мок UM: без спутников (только центральные гало) против случайного прореживания до того же числа;
    и центральные с наибольшей массой до полной плотности SDSS. Реальное пространство и ось z."""
    nbar, _ = sdss_density()
    X, dS, L_box, info, sat = um_galaxies(nbar, "obs_sm", with_sat=True)
    n_c = int((~sat).sum())
    Z = X.copy()
    Z[:, 2] = (Z[:, 2] + dS[:, 2]) % L_box
    out = {"n": len(X), "n_central": n_c, "runs": {}}
    refs = {}
    rng = np.random.default_rng(12)
    sets = {"centrals_real": X[~sat], "centrals_zspace": Z[~sat]}
    for sd in seeds:
        idx = np.random.default_rng(sd).choice(len(X), n_c, replace=False)
        sets[f"dilution{sd}_real"], sets[f"dilution{sd}_zspace"] = X[idx], Z[idx]
    Xc, dSc, _, info_c = um_galaxies_centrals(nbar)
    Zc = Xc.copy()
    Zc[:, 2] = (Zc[:, 2] + dSc[:, 2]) % L_box
    sets["centrals_fulldensity_real"], sets["centrals_fulldensity_zspace"] = Xc, Zc
    out["info_centrals_fulldensity"] = info_c
    for name, P in sets.items():
        n = len(P)
        if n not in refs:
            Q = rng.random((n, 3)) * L_box
            refs[n] = cell_stats(periodic_pad(Q, L_box, pad), np.sort(np.random.default_rng(5).choice(n, min(n_core, n), replace=False)))
        t = time.time()
        core = np.sort(np.random.default_rng(5).choice(n, min(n_core, n), replace=False))
        r = cell_stats(periodic_pad(P, L_box, pad), core)
        r["vs_poisson"] = excess(r, refs[n])
        out["runs"][name] = r
        print(f"  {name:28s} N {n:6d} sd(lnV) {r['sd_log_volume']:.2f} excess {100 * r['vs_poisson']['excess_sym']:+.2f} ± {100 * r['vs_poisson']['err']:.2f} pp  ({time.time() - t:.0f} s)", flush=True)
    return out


def um_galaxies_centrals(nbar):
    """Только центральные гало (upid = -1) с наибольшей наблюдаемой звёздной массой до плотности nbar."""
    h = np.memmap(UM_FILE, dtype=UM_DTYPE, mode="r")
    L_box = UM_BOX / UM_H
    n = int(round(nbar * L_box ** 3))
    cen = np.where(np.asarray(h["upid"]) == -1)[0]
    sm = np.asarray(h["obs_sm"][cen])
    sel = cen[np.argpartition(-sm, n)[:n]]
    pos = np.asarray(h["pos"][sel], dtype=np.float64)
    Hz = 100 * UM_H * np.sqrt(UM_OM / UM_A ** 3 + 1 - UM_OM)
    return (pos[:, :3] / UM_H) % L_box, pos[:, 3:] / (UM_A * Hz), L_box, {"n": n, "log_sm_min": float(np.log10(np.asarray(h["obs_sm"][sel]).min()))}


def fof_groups(P, L_box, b_perp, ratio, los=2):
    """Анизотропный friends-of-friends: длина связи b_perp поперёк луча зрения и ratio·b_perp вдоль (ось los), периодично."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial import cKDTree
    Q = P.copy()
    Q[:, los] /= ratio
    box = np.full(3, L_box)
    box[los] /= ratio
    Q %= box
    pairs = cKDTree(Q, boxsize=box).query_pairs(b_perp, output_type="ndarray")
    n = len(P)
    g = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n))
    return connected_components(g, directed=False)[1]


def um_fof_tests(n_core=50000, pad=50.0, seeds=(1, 2, 3)):
    """Как «одна галактика на группу» в SDSS, но на моке: группы FoF в z-пространстве с длинами связи Tempel
    (0.34 Мпк/h·[1 + 1.4·arctan(z/0.09)] поперёк, ×10 вдоль луча зрения, при z = 0.07), самая массивная на группу;
    против случайного прореживания до того же числа. Положения: z-пространство и реальное."""
    nbar, _ = sdss_density()
    X, dS, L_box, info, sat = um_galaxies(nbar, "obs_sm", with_sat=True)
    h = np.memmap(UM_FILE, dtype=UM_DTYPE, mode="r")
    Z = X.copy()
    Z[:, 2] = (Z[:, 2] + dS[:, 2]) % L_box
    b = 0.34 * (1 + 1.4 * np.arctan(0.07 / 0.09)) / UM_H  # Мпк
    out = {"b_perp_Mpc": b, "ratio": 10, "runs": {}}
    nb = int(round(nbar * L_box ** 3))
    allsm = np.asarray(h["obs_sm"])
    sel = np.argpartition(-allsm, nb)[:nb]  # тот же порядок, что в um_galaxies
    sm = allsm[sel]
    rng = np.random.default_rng(13)
    refs = {}
    for scale in (1.0, 0.5):
        lab = fof_groups(Z, L_box, b * scale, 10)
        order = np.lexsort((-sm, lab))
        first = np.ones(len(order), bool)
        first[1:] = lab[order][1:] != lab[order][:-1]
        one = np.sort(order[first])
        mult = np.bincount(lab)
        frac_sat_removed = float(np.mean(sat[np.setdiff1d(np.arange(len(X)), one)]))
        print(f"  FoF b x{scale}: {len(mult)} groups, one per group {len(one)}; removed galaxies that are UM satellites: {100 * frac_sat_removed:.0f}%; centrals removed {int((~sat).sum() - (~sat[one]).sum())}", flush=True)
        out[f"fof_x{scale}"] = {"n_one": int(len(one)), "removed_sat_frac": frac_sat_removed}
        sets = {f"fof_x{scale}_one_zspace": Z[one], f"fof_x{scale}_one_real": X[one]}
        if scale == 1.0:
            for sd in seeds:
                idx = np.random.default_rng(sd).choice(len(X), len(one), replace=False)
                sets[f"dil{sd}_zspace"], sets[f"dil{sd}_real"] = Z[idx], X[idx]
        for name, P in sets.items():
            n = len(P)
            if n not in refs:
                Q = rng.random((n, 3)) * L_box
                refs[n] = cell_stats(periodic_pad(Q, L_box, pad), np.sort(np.random.default_rng(5).choice(n, min(n_core, n), replace=False)))
            core = np.sort(np.random.default_rng(5).choice(n, min(n_core, n), replace=False))
            r = cell_stats(periodic_pad(P, L_box, pad), core)
            r["vs_poisson"] = excess(r, refs[n])
            out["runs"][name] = r
            print(f"  {name:24s} N {n:6d} sd(lnV) {r['sd_log_volume']:.2f} excess {100 * r['vs_poisson']['excess_sym']:+.2f} ± {100 * r['vs_poisson']['err']:.2f} pp", flush=True)
    return out


def um_pooled(n_extra=4, n_core=50000, pad=50.0):
    """Пересчёт избытков мока UM с объединённым пуассоновским эталоном (исходный + n_extra новых, тот же размер)."""
    path = HERE / "data" / "robustness_um.json"
    um = json.loads(path.read_text())
    for r in um["runs"].values():  # json превращает ключи F в строки
        r["byF"] = {int(k): v for k, v in r["byF"].items()}
    L_box = um["info_obs_sm"]["L_box_Mpc"]
    refs = [um["runs"]["poisson"]]
    for k in range(n_extra):
        rng = np.random.default_rng(500 + k)
        Q = rng.random((rng.poisson(um["nbar"] * L_box ** 3), 3)) * L_box
        core = np.sort(np.random.default_rng(5).choice(len(Q), min(n_core, len(Q)), replace=False))
        refs.append(cell_stats(periodic_pad(Q, L_box, pad), core))
        print(f"  extra Poisson ref {k}: sym {refs[-1]['sym']:.4f}", flush=True)
    ref = pooled_ref(refs)
    out = {"n_refs": len(refs), "ref_sym": [r["sym"] for r in refs], "excess": {}}
    for name, r in um["runs"].items():
        if name == "poisson":
            continue
        e = excess(r, ref)
        out["excess"][name] = e
        print(f"  {name:18s} excess {100 * e['excess_sym']:+.2f} ± {100 * e['err']:.2f} pp (single ref: {100 * r['vs_poisson']['excess_sym']:+.2f})")
    z = [out["excess"][f"obs_sm_zspace_{a}"] for a in "xyz"]
    out["zspace_mean"] = {"excess_sym": float(np.mean([e["excess_sym"] for e in z])), "err": float(np.mean([e["err"] for e in z]))}
    print(f"  z-space mean: {100 * out['zspace_mean']['excess_sym']:+.2f} ± {100 * out['zspace_mean']['err']:.2f} pp")
    return out


def lum_compare(n_ref=3, n_core=50000, pad=50.0):
    """Зависимость от порога светимости: SDSS (объединённые эталоны: сохранённый + n_ref новых) и мок UM при той же
    плотности, что у каждого порога SDSS (самые массивные по наблюдаемой звёздной массе), реальное и z-пространство."""
    lum = json.loads((HERE / "data" / "robustness_lum.json").read_text())
    nbar0, _ = sdss_density()
    tags = ["M<-20.55", "M<-21.0", "M<-21.5", "M<-22.0"]
    out = {"sdss": {}, "um": {}}
    h = np.memmap(UM_FILE, dtype=UM_DTYPE, mode="r")
    L_box = UM_BOX / UM_H
    allsm = np.asarray(h["obs_sm"])
    Hz = 100 * UM_H * np.sqrt(UM_OM / UM_A ** 3 + 1 - UM_OM)
    for k, tag in enumerate(tags):
        g = lum[tag]["galaxies"]
        g["byF"] = {int(f): v for f, v in g["byF"].items()}
        rr = [lum[tag]["random"]]
        rr[0]["byF"] = {int(f): v for f, v in rr[0]["byF"].items()}
        for j in range(n_ref):
            Pr, core_r = matched_random(lum[tag]["n"], 700 + 10 * k + j)
            rr.append(cell_stats(Pr, core_r))
        e = excess(g, pooled_ref(rr))
        out["sdss"][tag] = {"n": lum[tag]["n"], "cells": g["cells"], **e}
        print(f"  SDSS {tag:9s} n {lum[tag]['n']:6d} excess {100 * e['excess_sym']:+.2f} ± {100 * e['err']:.2f} pp (single ref {100 * g['vs_random']['excess_sym']:+.2f})", flush=True)
        nbar = nbar0 * lum[tag]["n"] / lum["M<-20.55"]["n"]
        n = int(round(nbar * L_box ** 3))
        sel = np.argpartition(-allsm, n)[:n]
        pos = np.asarray(h["pos"][sel], dtype=np.float64)
        X = (pos[:, :3] / UM_H) % L_box
        Z = X.copy()
        Z[:, 2] = (Z[:, 2] + pos[:, 5] / (UM_A * Hz)) % L_box
        rng = np.random.default_rng(900 + k)
        refs = []
        for j in range(n_ref + 1):
            Q = rng.random((rng.poisson(nbar * L_box ** 3), 3)) * L_box
            refs.append(cell_stats(periodic_pad(Q, L_box, pad), np.sort(rng.choice(len(Q), min(n_core, len(Q)), replace=False))))
        ref = pooled_ref(refs)
        core = np.sort(np.random.default_rng(5).choice(n, min(n_core, n), replace=False))
        res = {"n": n, "log_sm_min": float(np.log10(allsm[sel].min()))}
        for name, P in (("real", X), ("zspace", Z)):
            r = cell_stats(periodic_pad(P, L_box, pad), core)
            res[name] = {"cells": r["cells"], "sd_log_volume": r["sd_log_volume"], **excess(r, ref)}
        out["um"][tag] = res
        print(f"  UM   {tag:9s} n {n:6d} log M* > {res['log_sm_min']:.2f}: real {100 * res['real']['excess_sym']:+.2f} ± {100 * res['real']['err']:.2f}, z-space {100 * res['zspace']['excess_sym']:+.2f} ± {100 * res['zspace']['err']:.2f} pp", flush=True)
    return out


if __name__ == "__main__":
    what = sys.argv[1:] or ["fog", "toy"]
    path = HERE / "data" / "robustness.json"
    res = json.loads(path.read_text()) if path.exists() else {}
    if "fog" in what:
        res["fog"] = fog_test()
    if "toy" in what:
        res["toy"] = toy_tests()
    if "groups" in what:
        gp = HERE / "data" / "robustness_groups.json"
        if "pooled" in what:
            (HERE / "data" / "robustness_groups_pooled.json").write_text(json.dumps(group_pooled(), indent=1))
        elif "dilution" in what:  # ещё реализации случайного прореживания к уже посчитанному
            g = json.loads(gp.read_text())
            g["dilution_seeds"] = group_dilution(g)
            gp.write_text(json.dumps(g, indent=1))
        else:
            gp.write_text(json.dumps(group_tests(), indent=1))
        sys.exit(0)
    if "um" in what:
        if "pooled" in what:
            (HERE / "data" / "robustness_um_pooled.json").write_text(json.dumps(um_pooled(), indent=1))
        elif "fof" in what:
            (HERE / "data" / "robustness_um_fof.json").write_text(json.dumps(um_fof_tests(), indent=1))
        elif "sat" in what:
            (HERE / "data" / "robustness_um_sat.json").write_text(json.dumps(um_sat_tests(), indent=1))
        else:
            (HERE / "data" / "robustness_um.json").write_text(json.dumps(um_tests(), indent=1))
        sys.exit(0)
    if "lognormal" in what:
        if "fine" in what:  # тот же мок с ячейкой сетки 0.82 Мпк вместо 1.64: малый куб, больше зёрен
            r = lognormal_tests(seeds=(1, 2, 3, 4, 5, 6), n_core=30000, L_box=210.0, Ng=256, variants=((1.2, 300.0),))
            (HERE / "data" / "robustness_lognormal_fine.json").write_text(json.dumps(r, indent=1))
        else:
            (HERE / "data" / "robustness_lognormal.json").write_text(json.dumps(lognormal_tests(), indent=1))
        sys.exit(0)
    if "lop" in what:
        (HERE / "data" / "robustness_lop.json").write_text(json.dumps(lop_tests(), indent=1))
        sys.exit(0)
    if "env" in what:
        (HERE / "data" / "robustness_env.json").write_text(json.dumps(env_tests(), indent=1))
        sys.exit(0)
    if "shape" in what:
        (HERE / "data" / "robustness_shape.json").write_text(json.dumps(shape_tests(), indent=1))
        sys.exit(0)
    if "lumcmp" in what:
        (HERE / "data" / "robustness_lumcmp.json").write_text(json.dumps(lum_compare(), indent=1))
        sys.exit(0)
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
