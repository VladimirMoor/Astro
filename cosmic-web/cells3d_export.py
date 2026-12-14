"""Настоящие 3D-ячейки Вороного галактик SDSS и случайных точек для интерактивной сцены на сайте.

Тонкий слой внутри объёмно-ограниченной выборки web.py: ось X — по прямому восхождению, ось Y — по лучу
зрения (от наблюдателя), ось Z — по склонению (толщина слоя). Ячейки считаются по всем галактикам вокруг
слоя (с запасом), так что они точные; для показа обрезаются по квадрату X-Y. Число граней F и объём V —
у полной (необрезанной) ячейки. Случайные точки: та же средняя плотность, что у галактик в слое, в том же объёме.
Выход: site/data/cosmic_cells.json
"""
import json
import pathlib

import numpy as np
from scipy.spatial import ConvexHull, HalfspaceIntersection, Voronoi

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE.parent / "site" / "data" / "cosmic_cells.json"

src = (HERE / "web.py").read_text()
ns = {"__file__": str(HERE / "web.py")}
exec(src.split("HERE = ")[0], ns)  # импорты
exec("\n".join(l for l in src.split("def analyse")[0].splitlines() if "topology" not in l and "sys.path" not in l), ns)
D, xyz, M_LIM_APP, Z_MIN, Z_MAX = ns["D"], ns["xyz"], ns["M_LIM_APP"], ns["Z_MIN"], ns["Z_MAX"]

# центр слоя и его размеры (Мпк)
RA0, DEC0, Z0 = 185.0, 30.0, 0.066
HALF_XY, HALF_T, MARGIN = 36.0, 6.0, 30.0


def frame():
    c = xyz(np.array([RA0]), np.array([DEC0]), np.array([D(Z0)]))[0]
    ey = c / np.linalg.norm(c)  # луч зрения
    ez = np.array([0.0, 0.0, 1.0]); ez = ez - ey * ez.dot(ey); ez /= np.linalg.norm(ez)  # к северу
    ex = np.cross(ey, ez)
    return c, np.vstack([ex, ey, ez])


def cells(P, tag):
    """P: точки в локальной системе слоя. Возвращает ячейки генераторов внутри слоя."""
    box = (np.abs(P[:, 0]) < HALF_XY + MARGIN) & (np.abs(P[:, 1]) < HALF_XY + MARGIN) & (np.abs(P[:, 2]) < HALF_T + MARGIN)
    Q = P[box]
    gen = np.where((np.abs(Q[:, 0]) < HALF_XY) & (np.abs(Q[:, 1]) < HALF_XY) & (np.abs(Q[:, 2]) < HALF_T))[0]
    vor = Voronoi(Q)
    nb = [[] for _ in range(len(Q))]
    for a, b in vor.ridge_points:
        nb[a].append(b); nb[b].append(a)
    clip = np.array([[1, 0, 0, -HALF_XY], [-1, 0, 0, -HALF_XY], [0, 1, 0, -HALF_XY], [0, -1, 0, -HALF_XY]], float)
    out = []
    for i in gen:
        reg = vor.regions[vor.point_region[i]]
        if -1 in reg or not reg:
            continue
        p = Q[i]
        vol = ConvexHull(vor.vertices[reg]).volume
        # полуплоскости ячейки: n·x <= n·m, n = q - p, m = (p+q)/2  →  [n, -n·m]
        hs = [np.r_[Q[j] - p, -(Q[j] - p).dot((Q[j] + p) / 2)] for j in nb[i]]
        hs = np.vstack(hs + list(clip))
        try:
            V = HalfspaceIntersection(hs, p).intersections
        except Exception:
            continue
        h = ConvexHull(V)
        V = h.points[h.vertices]
        idx = {v: k for k, v in enumerate(h.vertices)}
        # грани: треугольники оболочки с одной плоскостью → многоугольник с упорядоченными вершинами
        faces = {}
        for s, eq in zip(h.simplices, h.equations):
            faces.setdefault(tuple(np.round(eq, 5)), set()).update(s.tolist())
        F_out = []
        for eq, vs in faces.items():
            vs = [idx[v] for v in vs]
            n = np.array(eq[:3]); ctr = V[vs].mean(0)
            u = V[vs[0]] - ctr; u /= np.linalg.norm(u); w = np.cross(n, u)
            ang = [np.arctan2((V[k] - ctr).dot(w), (V[k] - ctr).dot(u)) for k in vs]
            F_out.append([vs[k] for k in np.argsort(ang)])
        out.append({"g": np.round(p, 2).tolist(), "v": np.round(V, 2).ravel().tolist(), "f": F_out,
                    "F": len(nb[i]), "lv": round(float(np.log10(vol)), 3),
                    "cut": bool(np.abs(V[:, :2]).max() > HALF_XY - 1e-3)})
    Fs = np.array([c["F"] for c in out]); lv = np.array([c["lv"] for c in out])
    print(f"{tag:9s} generators {len(gen)}  cells {len(out)}  F {Fs.mean():.2f}±{Fs.std():.2f}  sd(ln V) {lv.std() * np.log(10):.2f}")
    return out


if __name__ == "__main__":
    raw = np.genfromtxt(HERE / "data" / "sdss_mgs.csv", delimiter=",", names=True, skip_header=1)
    ra, dec, z = raw["ra"], raw["dec"], raw["z"]
    m = raw["petroMag_r"] - raw["extinction_r"]
    M = m - 5 * np.log10(D(z) * (1 + z) * 1e5)
    M_lim = M_LIM_APP - 5 * np.log10(D(Z_MAX) * (1 + Z_MAX) * 1e5)
    keep = (z > Z_MIN) & (z < Z_MAX) & (M < M_lim)
    c, R = frame()
    P = (xyz(ra[keep], dec[keep], D(z[keep])) - c) @ R.T
    gal = cells(P, "galaxies")
    # случайные точки той же средней плотности, что у галактик внутри слоя (столько же ячеек в слое)
    in_slab = (np.abs(P[:, 0]) < HALF_XY) & (np.abs(P[:, 1]) < HALF_XY) & (np.abs(P[:, 2]) < HALF_T)
    dens = in_slab.sum() / (8 * HALF_XY ** 2 * HALF_T)
    vol_big = 8 * (HALF_XY + MARGIN) ** 2 * (HALF_T + MARGIN)
    n = int(round(dens * vol_big))
    rng = np.random.default_rng(3)
    Pr = (rng.random((n, 3)) * 2 - 1) * np.array([HALF_XY + MARGIN, HALF_XY + MARGIN, HALF_T + MARGIN])
    rnd = cells(Pr, "random")
    meta = {"ra": RA0, "dec": DEC0, "z": Z0, "half_xy": HALF_XY, "half_t": HALF_T, "density": round(float(dens), 5),
            "axes": {"x": "RA", "y": "line of sight (away from observer)", "z": "Dec"}, "M_lim": round(float(M_lim), 2)}
    OUT.write_text(json.dumps({"meta": meta, "galaxies": gal, "random": rnd}, separators=(",", ":")))
    print(OUT, f"{OUT.stat().st_size / 1e3:.0f} kB", f"density {dens:.5f} /Mpc^3")
