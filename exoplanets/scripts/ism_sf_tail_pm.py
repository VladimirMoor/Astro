"""Что управляет хвостом: скорость относительно облака или собственное движение звезды? (двенадцатая часть REPORT.md)
Пыль зависит от |μ − μ_облака|; эффекты смешения с соседями при движении звезды по небу — от |μ| самой звезды.
Звёзды делятся на трети по обеим величинам (3 × 3); в каждой клетке — вклад класса |z| в избыток SF_G на пару.
Затем по клеткам подгоняется вклад = a + b·(v_отн/20) + c·(|μ|/20). Выход: sf_tail_pm.json."""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402
from ism_colour_trends import robust_sd  # noqa: E402
from ism_sf_tail import CLASSES  # noqa: E402

res = {}
rng = np.random.default_rng(9)
for k in (7, 8, 9):
    rows = []  # (класс, v, mu, вклад, ошибка)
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
        a, ja, jb = a[ok], ja[ok], jb[ok]
        X, Y = R[ja, k, 0], R[jb, k, 0]
        m = np.isfinite(X) & np.isfinite(Y)
        X, Y, aa = X[m], Y[m], a[m]
        if len(X) < 300:
            continue
        (px, py), dc = S.CLOUD[name]
        v = np.hypot(s["pmra"][aa] - px, s["pmdec"][aa] - py)
        mu = np.hypot(s["pmra"][aa], s["pmdec"][aa])
        sd, med = robust_sd(np.r_[X, Y]), np.median(np.r_[X, Y])
        edges = [c[1] for c in CLASSES[:-1]]
        cx = np.digitize(np.abs(X - med) / sd, edges)
        cy = np.digitize(np.abs(Y - med) / sd, edges)
        gv = np.digitize(v, np.quantile(v, [1 / 3, 2 / 3]))
        gm = np.digitize(mu, np.quantile(mu, [1 / 3, 2 / 3]))
        for i in range(3):
            for j in range(3):
                mm = (gv == i) & (gm == j)
                if mm.sum() < 30:
                    continue
                for c in range(len(CLASSES)):
                    contrib = lambda q: (np.where(cx[q] == c, X[q], 0).sum() - np.where(cy[q] == c, Y[q], 0).sum()) / len(q)
                    q0 = np.flatnonzero(mm)
                    val = contrib(q0)
                    bs = [contrib(rng.choice(q0, len(q0))) for _ in range(100)]
                    rows.append((name, c, float(np.median(v[mm])), float(np.median(mu[mm])), float(val), float(np.std(bs)), int(mm.sum())))
    out = {}
    for c in range(len(CLASSES)):
        rr = [r for r in rows if r[1] == c and r[5] > 0]
        names = sorted({r[0] for r in rr})
        A = np.array([[1.0 * (r[0] == n) for n in names] + [r[2] / 20, r[3] / 20] for r in rr])
        y = np.array([r[4] for r in rr])
        w = 1 / np.array([r[5] for r in rr])
        sol, *_ = np.linalg.lstsq(A * w[:, None], y * w, rcond=None)
        cov = np.linalg.pinv((A * w[:, None]).T @ (A * w[:, None]))
        chi = float((((A @ sol) - y) * w) ** 2 @ np.ones(len(y)))
        dof = len(y) - len(sol)
        e = np.sqrt(np.diag(cov) * max(chi / dof, 1))
        out[f"{CLASSES[c][0]}-{CLASSES[c][1]}"] = {"b_vrel": [float(sol[-2]), float(e[-2])], "c_mu": [float(sol[-1]), float(e[-1])],
                                                   "chi2": chi, "dof": dof}
        print(f"интервал бин {k}, |z| {CLASSES[c][0]}–{CLASSES[c][1]}: на 20 мсд/год  v_отн {sol[-2]:+.2f} ± {e[-2]:.2f},  |μ| {sol[-1]:+.2f} ± {e[-1]:.2f}  (χ² {chi:.0f}/{dof})", flush=True)
    res[k] = {"fits": out, "cells": rows}
json.dump(res, open(S.OUT / "sf_tail_pm.json", "w"), indent=1)
