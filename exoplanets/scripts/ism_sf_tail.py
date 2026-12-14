"""Хвост распределения структурных функций (двенадцатая часть REPORT.md): плотные сгустки пыли или переменные звёзды?

β зависит от порога отсечения выбросов (одиннадцатая часть). Здесь избыток «за облаком − партнёр» в каждом бине
интервала раскладывается по классам отклонения звезды |z| = |SF − медиана| / робастный σ (по обеим выборкам):
ядро < 4, 4–8, 8–20, > 20. Для каждого класса:
- избыток числа звёзд за облаком над партнёрами (переменные звёзды должны встречаться одинаково часто);
- вклад класса в средний избыток SF_G;
- цвет вклада: (ΣCov(ΔBP,ΔG)_за облаком − Σ_партнёры) / (ΣSF_G_за облаком − Σ_партнёры), то же для RP;
- рост со скоростью: вклад класса у быстрой трети звёзд против медленной.
Кривые без общей моды поля (кэш <name>_sf4.npz, scripts/ism_sf.py sf4). Выход: results/ism_trends/sf_tail.json."""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402
from ism_colour_trends import robust_sd  # noqa: E402

CLASSES = [(0, 4), (4, 8), (8, 20), (20, np.inf)]
BINS = [5, 6, 7, 8, 9]
NBOOT = 300


def load(name, cache="sf4"):
    s, V, a, b = S.pairs(name, *S.FIELDS[name], match=S.MATCH)
    z = np.load(S.CACHE / f"{name}_{cache}.npz")
    o = np.argsort(z["source_id"])
    zid, R = z["source_id"][o], z["r"][o]

    def idx(ix):
        j = np.clip(np.searchsorted(zid, s["source_id"][ix]), 0, len(zid) - 1)
        return np.where(zid[j] == s["source_id"][ix], j, -1)
    ja, jb = idx(a), idx(b)
    ok = (ja >= 0) & (jb >= 0)
    a, ja, jb = a[ok], ja[ok], jb[ok]
    (px, py), dc = S.CLOUD[name]
    v = np.hypot(s["pmra"][a] - px, s["pmdec"][a] - py)
    grp = np.digitize(v, np.quantile(v, [1 / 3, 2 / 3]))
    return R[ja], R[jb], grp


def stats(X, Y, cls_x, cls_y, grp, n):
    """Суммы по классам: число, ΣSF_G, ΣCov_BG, ΣCov_RG (за облаком − партнёры), всё делённое на число пар n."""
    out = np.zeros((len(CLASSES), 4))
    sp = np.zeros((len(CLASSES), 3))  # вклад в SF_G по третям скорости (на пару своей трети)
    for c in range(len(CLASSES)):
        mx, my = cls_x == c, cls_y == c
        out[c, 0] = (mx.sum() - my.sum()) / n
        for q, col in ((1, 0), (2, 7), (3, 8)):
            out[c, q] = (X[mx, col].sum() - Y[my, col].sum()) / n
        for g in range(3):
            ng = max((grp == g).sum(), 1)
            sp[c, g] = (X[mx & (grp == g), 0].sum() - Y[my & (grp == g), 0].sum()) / ng
    return out, sp


if __name__ == "__main__":
    res = {"classes": [list(map(float, c)) for c in CLASSES], "bins": {}}
    rng = np.random.default_rng(5)
    for k in BINS:
        tot, totsp, boots, lag = 0, 0, [], []
        per = []
        for name in S.CLOUD:
            RA, RB, grp = load(name)
            X, Y = RA[:, k], RB[:, k]
            m = np.all(np.isfinite(X[:, [0, 7, 8]]), 1) & np.all(np.isfinite(Y[:, [0, 7, 8]]), 1)
            X, Y, g = X[m], Y[m], grp[m]
            if len(X) < 50:
                continue
            lag.append(np.nanmedian(X[:, 2]))
            sd, med = robust_sd(np.r_[X[:, 0], Y[:, 0]]), np.median(np.r_[X[:, 0], Y[:, 0]])
            edges = [c[1] for c in CLASSES[:-1]]
            cx = np.digitize(np.abs(X[:, 0] - med) / sd, edges)
            cy = np.digitize(np.abs(Y[:, 0] - med) / sd, edges)
            o, spd = stats(X, Y, cx, cy, g, len(X))
            bs = []
            for _ in range(NBOOT):
                j = rng.integers(0, len(X), len(X))
                bs.append(stats(X[j], Y[j], cx[j], cy[j], g[j], len(X)))
            w = len(X)
            per.append((w, o, spd, bs))
        W = sum(p[0] for p in per)
        O = sum(p[0] * p[1] for p in per) / W
        SP = sum(p[0] * p[2] for p in per) / W
        BO = np.array([sum(p[0] * p[3][i][0] for p in per) / W for i in range(NBOOT)])
        BS = np.array([sum(p[0] * p[3][i][1] for p in per) / W for i in range(NBOOT)])
        rows = []
        for c in range(len(CLASSES)):
            cum = O[: c + 1].sum(0)  # всё до этого класса включительно = отсечение на его верхней границе
            bcum = BO[:, : c + 1].sum(1)
            rows.append({
                "count_excess_per_pair": [float(O[c, 0]), float(BO[:, c, 0].std())],
                "D_G": [float(O[c, 1]), float(BO[:, c, 1].std())],
                "BP/G": [float(O[c, 2] / O[c, 1]), float(np.std(BO[:, c, 2] / BO[:, c, 1]))],
                "RP/G": [float(O[c, 3] / O[c, 1]), float(np.std(BO[:, c, 3] / BO[:, c, 1]))],
                "D_G_by_speed": [[float(SP[c, g]), float(BS[:, c, g].std())] for g in range(3)],
                "fast_minus_slow": [float(SP[c, 2] - SP[c, 0]), float((BS[:, c, 2] - BS[:, c, 0]).std())],
                "cum_D_G": [float(cum[1]), float(bcum[:, 1].std())],
                "cum_BP/G": [float(cum[2] / cum[1]), float(np.std(bcum[:, 2] / bcum[:, 1]))],
                "cum_RP/G": [float(cum[3] / cum[1]), float(np.std(bcum[:, 3] / bcum[:, 1]))]})
        res["bins"][k] = {"lag": float(np.median(lag)), "pairs": int(W), "classes": rows}
        print(f"\nбин {k}, интервал {np.median(lag):.2f} г, пар {W}")
        for (lo, hi), r in zip(CLASSES, rows):
            print(f"  |z| {lo:>2}–{hi:<4}: лишних звёзд {1e3 * r['count_excess_per_pair'][0]:+6.1f}±{1e3 * r['count_excess_per_pair'][1]:.1f} ‰ | "
                  f"D_G {r['D_G'][0]:+6.2f}±{r['D_G'][1]:.2f} | BP/G {r['BP/G'][0]:5.2f}±{r['BP/G'][1]:.2f} RP/G {r['RP/G'][0]:5.2f}±{r['RP/G'][1]:.2f} | "
                  f"быстрые−медленные {r['fast_minus_slow'][0]:+6.2f}±{r['fast_minus_slow'][1]:.2f} | накопл. D {r['cum_D_G'][0]:6.2f} BP/G {r['cum_BP/G'][0]:.2f} RP/G {r['cum_RP/G'][0]:.2f}", flush=True)
    json.dump(res, open(S.OUT / "sf_tail.json", "w"), indent=1)
