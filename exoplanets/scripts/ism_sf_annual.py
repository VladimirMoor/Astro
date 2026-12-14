"""«Годичный параллакс» пылевого экрана (часть 22 REPORT.md). Gaia обходит Солнце, и луч к звезде за облаком
смещается в облаке на (1 − d_c/d)·ΔO⊥: сильнее всего через полгода, почти не смещается через год. Поэтому у звёзд,
медленно движущихся относительно облака, изменения пыли за 0,5, 1,5, 2,5 года должны быть больше, чем за 1, 2, 3 года
(«пила» поверх роста от собственного движения). Узкие окна интервалов: 0,4–0,6, 0,9–1,1, …, 2,9–3,1 года.
Линейная SF (среднее Δm² − шум) по исходной G, без вычитания общей моды поля (как в кэше sf2ms). Избыток = за облаком − партнёр, по третям скорости.
Модель: D = A_облако·(Δx/15)^(2β) с A, β из sf_final.json и Δx тех же окон (с параллаксом и без).
Запуск: <python> scripts/ism_sf_annual.py [облака]. Кэш data/ism_trends/<name>_annual.npz; выход sf_annual.json."""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402

EDGES_A = np.array([0.4, 0.6, 0.9, 1.1, 1.4, 1.6, 1.9, 2.1, 2.4, 2.6, 2.9, 3.1])
WIN = list(range(0, len(EDGES_A) - 1, 2))  # чётные — окна, нечётные — промежутки


def compute(name):
    f = S.CACHE / f"{name}_annual.npz"
    if f.exists():
        return
    S.EDGES, S.NB = EDGES_A, len(EDGES_A) - 1
    s, V, a, b = S.pairs(name, *S.FIELDS[name], match=S.MATCH)
    ix = np.unique(np.r_[a, b])
    need = s["source_id"][ix]
    pos = {int(q): (s["ra"][k], s["dec"][k]) for q, k in zip(need, ix)}
    ep = np.load(S.CACHE / f"{name}_epoch.npz")
    sid = ep["source_id"]
    sel = np.isin(sid, need)
    sid, t, g = sid[sel], ep["g_obs_time"][sel].astype(float), ep["g_mag"][sel].astype(float)
    sg = 1.0857 / ep["g_flux_over_error"][sel].astype(float)
    ok = np.isfinite(t) & np.isfinite(g) & np.isfinite(sg) & (sg > 0)
    sid, t, g, sg = sid[ok], t[ok], g[ok], sg[ok]
    o = np.argsort(sid, kind="stable")
    sid, t, g, sg = sid[o], t[o], g[o], sg[o]
    cut = np.flatnonzero(np.diff(sid)) + 1
    ids, R = [], []
    for p, q in zip(np.r_[0, cut], np.r_[cut, len(sid)]):
        if q - p < 25:
            continue
        ra, dec = pos[int(sid[p])]
        R.append(S.star_sf2(t[p:q], g[p:q], sg[p:q], ra, dec, est="ms"))
        ids.append(sid[p])
    np.savez(f, source_id=np.array(ids), r=np.array(R))
    print(name, "звёзд", len(ids), flush=True)


def cells(name):
    S.EDGES, S.NB = EDGES_A, len(EDGES_A) - 1
    out = {}
    for plx in (True, False):
        rows = S.cloud_cells2(name, nboot=100, clip=1e9, cache="annual", plx=plx)
        out["plx" if plx else "pm_only"] = [r for r in rows if r["bin"] in WIN]
    return out


if __name__ == "__main__":
    names = sys.argv[1:] or list(S.CLOUD)
    for n in names:
        compute(n)
    fin = json.load(open(S.OUT / "sf_final.json"))["fit_dx_lag0.3"]
    beta = fin["slope"]
    res = {}
    for n in names:
        c = cells(n)
        A = fin["A"][n]
        res[n] = c
        for g in range(3):
            obs = [r for r in c["plx"] if r["group"] == g]
            pm = {r["bin"]: r for r in c["pm_only"] if r["group"] == g}
            line = []
            for r in obs:
                m1 = A * (r["dx"] / 15) ** (2 * beta)
                m0 = A * (pm[r["bin"]]["dx"] / 15) ** (2 * beta)
                line.append(f"{r['lag']:.1f}г D {r['D']:5.2f}±{r['D_err']:.2f} (модель {m1:.2f}, без параллакса {m0:.2f})")
            print(f"{n:11s} треть {g} v {obs[0]['v']:.1f}: " + " | ".join(line), flush=True)
    json.dump(res, open(S.OUT / "sf_annual.json", "w"), indent=1)
