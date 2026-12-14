"""Соседи в окне Gaia (часть 23 REPORT.md). Если рядом со звездой (≲ 3″) есть другой источник, его вклад в окно
меняется с углом сканирования и медленно — по мере того, как соседи расходятся собственным движением. Это даёт
избыток, не зависящий от скорости звезды относительно облака. Пары делятся на «чистые» (у обеих звёзд RUWE < 1,2,
ipd_frac_multi_peak = 0 и нет соседа из выборки ближе 5″) и остальные; для каждой части — β_v, β_t, β по Δx/Δt
и избыток на 3–5 годах. Линейная SF с вычитанием общей моды (sf4ms), без отсечения. Выход: sf_crowd.json."""
import json
import pathlib
import sys

import numpy as np
from scipy.spatial import cKDTree

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402
import ism_sf_exponents as E  # noqa: E402


def clean_mask(s):
    ra, de = np.radians(s["ra"]), np.radians(s["dec"])
    xyz = np.c_[np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)]
    tr = cKDTree(xyz)
    d, _ = tr.query(xyz, k=2)
    nn = np.degrees(d[:, 1]) * 3600
    ipd = np.nan_to_num(s["ipd_frac_multi_peak"].astype(float), nan=0)
    ru = np.nan_to_num(s["ruwe"].astype(float), nan=9)
    return (nn > 5) & (ipd == 0) & (ru < 1.2)


def sel_clean(want):
    def f(s, a, b):
        c = clean_mask(s)
        ok = c[a] & c[b]
        return ok if want else ~ok
    return f


if __name__ == "__main__":
    res = {}
    for lab, want in (("clean", True), ("crowded", False)):
        rows = []
        frac = {}
        for n in S.CLOUD:
            s, V, a, b = S.pairs(n, *S.FIELDS[n], match=S.MATCH)
            c = clean_mask(s)
            frac[n] = float(np.mean(c[a] & c[b]))
            rows += S.cloud_cells2(n, nboot=60, clip=1e9, cache="sf4ms", sel=sel_clean(want))
        r = E.exponents(rows)
        r["fit_dx"], r["fit_dt"] = S.fit(rows, "dx", 15.0, 0.3), S.fit(rows, "lag", 1.0, 0.3)
        C = {(x["name"], x["group"], x["bin"]): x for x in rows}
        rat = {}
        for n in S.CLOUD:
            lo, hi = C.get((n, 0, 8)), C.get((n, 2, 8))
            if lo and hi:
                rat[n] = [lo["D"], lo["D_err"], hi["D"], hi["D_err"]]
        r["slow_fast_bin8"], r["clean_fraction"], r["cells"] = rat, frac, rows
        res[lab] = r
        ds = r["diff_separate"]
        print(f"{lab:8s}: β_v {r['beta_v']['beta']:.3f} ± {r['beta_v']['err']:.3f}, β_t {ds['beta_t']:.3f} ± {ds['err_t']:.3f}; по Δx β {r['fit_dx']['slope']:.3f} χ² {r['fit_dx']['chi2']:.0f}/{r['fit_dx']['dof']}, по Δt χ² {r['fit_dt']['chi2']:.0f}", flush=True)
        print("   доля чистых пар: " + ", ".join(f"{k} {v:.2f}" for k, v in frac.items()), flush=True)
        print("   ~3,9 г медленные / быстрые: " + ", ".join(f"{k} {v[0]:.1f}±{v[1]:.1f} / {v[2]:.1f}±{v[3]:.1f}" for k, v in rat.items()), flush=True)
    json.dump(res, open(S.OUT / "sf_crowd.json", "w"), indent=1)
