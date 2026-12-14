"""Продолжение проверки «фон туманности» (часть 21): ошибка оценки фона сильнее у слабых звёзд, поэтому при фоновом
происхождении расхождение β_t − β_v на ярком фоне должно быть больше у слабых звёзд (G выше медианы), чем у ярких.
Выход: sf_background2.json."""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402
import ism_sf_exponents as E  # noqa: E402
from ism_sf_background import sel_bg  # noqa: E402

res = {}
for bg in (False, True):
    for faint in (False, True):
        lab = f"{'bg_bright' if bg else 'bg_faint'}_{'G_faint' if faint else 'G_bright'}"
        rows = []
        for n in S.CLOUD:
            f_bg = sel_bg(n, bg)

            def f(s, a, b, f_bg=f_bg, faint=faint):
                m = f_bg(s, a, b)
                g = s["phot_g_mean_mag"][a]
                med = np.nanmedian(g)
                return m & ((g > med) if faint else (g <= med))
            rows += S.cloud_cells2(n, nboot=60, clip=1e9, cache="sf4ms", sel=f)
        r = E.exponents(rows)
        r["fit_dx"], r["fit_dt"] = S.fit(rows, "dx", 15.0, 0.3), S.fit(rows, "lag", 1.0, 0.3)
        res[lab] = r
        ds = r["diff_separate"]
        print(f"{lab:20s} β_v {r['beta_v']['beta']:.3f} ± {r['beta_v']['err']:.3f}, β_t {ds['beta_t']:.3f} ± {ds['err_t']:.3f}, "
              f"разрыв {ds['beta_t'] - r['beta_v']['beta']:.2f} ± {np.hypot(ds['err_t'], r['beta_v']['err']):.2f}; χ² по Δx {r['fit_dx']['chi2']:.0f}, по Δt {r['fit_dt']['chi2']:.0f}", flush=True)
json.dump(res, open(S.OUT / "sf_background2.json", "w"), indent=1)
