"""Цвет классов хвоста по трендам за 5,5 года (двенадцатая часть REPORT.md). Наклоны BP, G, RP каждой звезды (кэш
<name>_trends3.npz) — проверенный в первых частях измеритель: ковариация наклонов разных полос не смещается шумом.
Для каждого класса |z| (по SF_G в бине ~4 года, кривые без общей моды) считается избыток «за облаком − партнёры»
Var(наклон G), Cov(BP,G)/Var(G), Cov(RP,G)/Var(G). Модель: избыток = пыль (1,33; 0,75) + часть только в G (0; 0):
доля пыли f = отношение / пылевое. Выход: sf_tail_trends.json."""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402
from ism_chroma import BANDS  # noqa: E402
from ism_colour_trends import robust_sd  # noqa: E402
from ism_sf_tail import CLASSES  # noqa: E402

K = 8
ib, ig, ir = BANDS.index("bp"), BANDS.index("g"), BANDS.index("rp")
per = {c: [] for c in range(len(CLASSES))}  # по облакам: (за облаком массив наклонов, партнёры)
for name in S.CLOUD:
    s, V, a, b = S.pairs(name, *S.FIELDS[name], match=S.MATCH)
    z = np.load(S.CACHE / f"{name}_sf4.npz")
    o = np.argsort(z["source_id"])
    zid, R = z["source_id"][o], z["r"][o]

    def idx(ix):
        j = np.clip(np.searchsorted(zid, s["source_id"][ix]), 0, len(zid) - 1)
        return np.where(zid[j] == s["source_id"][ix], j, -1)
    ja, jb = idx(a), idx(b)
    ok = (ja >= 0) & (jb >= 0)
    a, b, ja, jb = a[ok], b[ok], ja[ok], jb[ok]
    X, Y = R[ja, K, 0], R[jb, K, 0]
    m = np.isfinite(X) & np.isfinite(Y)
    sd, med = robust_sd(np.r_[X[m], Y[m]]), np.median(np.r_[X[m], Y[m]])
    edges = [c[1] for c in CLASSES[:-1]]
    cx, cy = np.digitize(np.abs(X - med) / sd, edges), np.digitize(np.abs(Y - med) / sd, edges)
    for c in range(len(CLASSES)):
        A, B = V[a][m & (cx == c)], V[b][m & (cy == c)]
        per[c].append((A[np.all(np.isfinite(A), 1)], B[np.all(np.isfinite(B), 1)]))


def summ(parts):
    t = np.zeros(4)
    for A, B in parts:
        for arr, sg in ((A, 1), (B, -1)):
            t += sg * np.array([len(arr), (arr[:, ig] ** 2).sum(), (arr[:, ib] * arr[:, ig]).sum(), (arr[:, ir] * arr[:, ig]).sum()])
    return t


rng = np.random.default_rng(3)
res = {}
for c in range(len(CLASSES)):
    t = summ(per[c])
    bs = []
    for _ in range(300):
        pp = [(A[rng.integers(0, len(A), len(A))] if len(A) else A, B[rng.integers(0, len(B), len(B))] if len(B) else B) for A, B in per[c]]
        u = summ(pp)
        bs.append((u[2] / u[1], u[3] / u[1]))
    bs = np.array(bs)
    rb, rr = t[2] / t[1], t[3] / t[1]
    res[f"{CLASSES[c][0]}-{CLASSES[c][1]}"] = {"extra_stars": int(t[0]), "var_g_excess": float(t[1]),
                                               "BP/G": [float(rb), float(bs[:, 0].std())], "RP/G": [float(rr), float(bs[:, 1].std())],
                                               "dust_fraction_from_BP": float(rb / 1.33), "dust_fraction_from_RP": float(rr / 0.75)}
    print(f"|z| {CLASSES[c][0]}–{CLASSES[c][1]}: лишних звёзд {t[0]:+.0f}; цвет избытка трендов BP/G {rb:.2f} ± {bs[:, 0].std():.2f}, "
          f"RP/G {rr:.2f} ± {bs[:, 1].std():.2f}; доля пыли по BP {rb / 1.33:.2f}, по RP {rr / 0.75:.2f}")
json.dump(res, open(S.OUT / "sf_tail_trends.json", "w"), indent=1)
