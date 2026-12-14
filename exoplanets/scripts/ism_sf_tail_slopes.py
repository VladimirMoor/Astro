"""Цвет звёзд хвоста напрямую (двенадцатая часть REPORT.md). Робастная ковариация по медианам смещается, когда сигнал
редкий и крупный (ступенька): поэтому для звёзд хвоста (|z| > 8 в бине ~4 года) цвет меряется прямо по кривой
блеска — наклон BP против G и RP против G по всем эпохам (МНК с отсечением 5σ, кривые без общей моды поля).
Сравниваются звёзды хвоста за облаком и у партнёров. Выход: sf_tail_slopes.json."""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402
from ism_colour_trends import robust_sd  # noqa: E402

K, ZMIN = 8, 8.0


def slope(x, y):
    m = np.isfinite(x) & np.isfinite(y)
    x, y = x[m], y[m]
    if len(x) < 20:
        return np.nan
    keep = np.ones(len(x), bool)
    for _ in range(4):
        if keep.sum() < 10:
            return np.nan
        c = np.polyfit(x[keep], y[keep], 1)
        r = y - np.polyval(c, x)
        sd = 1.4826 * np.median(np.abs(r[keep] - np.median(r[keep])))
        keep = np.abs(r) < 5 * max(sd, 1e-4)
    if keep.sum() < 10:
        return np.nan
    return float(np.polyfit(x[keep], y[keep], 1)[0])


res = {}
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
    ta = s["source_id"][a][m & ((X - med) / sd > ZMIN)]
    tb = s["source_id"][b][m & ((Y - med) / sd > ZMIN)]
    ep, mags, _ = S.common_mode(name)
    sid = ep["source_id"]
    out = {}
    for lab, ids in (("cloud", ta), ("partner", tb)):
        sel = np.isin(sid, ids)
        ss, g, bp, rp = sid[sel], mags["g"][sel], mags["bp"][sel], mags["rp"][sel]
        oo = np.argsort(ss, kind="stable")
        ss, g, bp, rp = ss[oo], g[oo], bp[oo], rp[oo]
        cut = np.flatnonzero(np.diff(ss)) + 1
        sl = [(slope(g[p:q], bp[p:q]), slope(g[p:q], rp[p:q])) for p, q in zip(np.r_[0, cut], np.r_[cut, len(ss)])]
        out[lab] = np.array(sl).tolist()
    res[name] = out
    ca, cb = np.array(out["cloud"]), np.array(out["partner"])
    print(f"{name:11s} хвост за облаком {len(ca):4d}: BP/G {np.nanmedian(ca[:, 0]):.2f} RP/G {np.nanmedian(ca[:, 1]):.2f} | "
          f"у партнёров {len(cb):4d}: BP/G {np.nanmedian(cb[:, 0]):.2f} RP/G {np.nanmedian(cb[:, 1]):.2f}", flush=True)
json.dump(res, open(S.OUT / "sf_tail_slopes.json", "w"))
A = np.concatenate([np.array(v["cloud"]) for v in res.values()])
B = np.concatenate([np.array(v["partner"]) for v in res.values()])
print("всего: за облаком", len(A), "медианы", np.nanmedian(A, 0).round(3), "| партнёры", len(B), np.nanmedian(B, 0).round(3))
