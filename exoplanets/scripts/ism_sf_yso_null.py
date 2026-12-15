"""Нуль-распределение для секторов (часть 24 REPORT.md): те же 4 сектора поля, что в ism_sf_yso.py, на искусственной
пыли без перестройки (клочковатый экран β = 0,38, ≤ 4000 пар на облако, кэш _inj.npz). Δχ²_σ сектора показывает,
какие значения дают шум и неоднородность выборки. Для сравнения с данными — те же сектора данных, урезанные до той же
доли пар (данные в секторе случайно прореживаются до числа пар искусственной выборки). Выход: sf_yso_null.json."""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402
import ism_sf_inject as I  # noqa: E402
from ism_sf_yso import sector  # noqa: E402

SIG = [0, 2.5, 5, 10, 20, 30, 40, 60]
if __name__ == "__main__":
    out = []
    for n in S.CLOUD:
        s, V, a, b = S.pairs(n, *S.FIELDS[n], match=S.MATCH)
        cx, cy = np.median(s["ra"][a]), np.median(s["dec"][a])
        z = np.load(S.CACHE / f"{n}_inj.npz")
        ninj = len(z["idx_a"])
        rng = np.random.default_rng(1)
        keep_ids = set(s["source_id"][a][rng.choice(len(a), min(ninj, len(a)), replace=False)].tolist())
        for k in range(4):
            sel, _ = sector(cx, cy, k)
            m = sel(s, z["idx_a"], z["idx_a"])
            if m.sum() < 150:
                continue
            ch = [S.fit(I.cells(n, "b0.38_clumpy", "ms", nboot=40, sig_pm=sg, sel=sel), "dx", 15.0, 0.3)["chi2"] for sg in SIG]

            def sel_d(s_, a_, b_, sel=sel):
                return sel(s_, a_, b_) & np.isin(s_["source_id"][a_], list(keep_ids))
            chd = [S.fit(S.cloud_cells2(n, nboot=40, clip=1e9, cache="sf4ms", sig_pm=sg, sel=sel_d), "dx", 15.0, 0.3)["chi2"] for sg in SIG]
            r = {"cloud": n, "sector": k, "pairs_inj": int(m.sum()), "dchi_inj": float(ch[0] - min(ch)), "dchi_data_thin": float(chd[0] - min(chd))}
            out.append(r)
            print(f"{n:11s} сектор {k}: пар {m.sum():4d}; Δχ²_σ искусств. {r['dchi_inj']:5.1f}, данные (прорежено) {r['dchi_data_thin']:5.1f}", flush=True)
    di = np.array([r["dchi_inj"] for r in out])
    dd = np.array([r["dchi_data_thin"] for r in out])
    print(f"искусственная пыль: медиана {np.median(di):.1f}, 90% {np.percentile(di, 90):.1f}, макс {di.max():.1f}; данные: медиана {np.median(dd):.1f}, макс {dd.max():.1f}; "
          f"секторов данных выше максимума искусственных: {(dd > di.max()).sum()} из {len(dd)}")
    json.dump(out, open(S.OUT / "sf_yso_null.json", "w"), indent=1)
