"""β по каждому облаку (семнадцатая часть REPORT.md): та же подгонка D = A·(Δx/15)^(2β) по интервалам ≥ 0,3 года
(линейная SF без общей моды, без отсечения; ячейки из sf_final.json) и модель со сдвигом на интервал.
Выход: sf_percloud.json."""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402

cells = json.load(open(S.OUT / "sf_final.json"))["cells"]
res = {}
for n in S.CLOUD:
    rr = [r for r in cells if r["name"] == n]
    f = S.fit(rr, "dx", 15.0, 0.3)
    t = S.fit(rr, "lag", 1.0, 0.3)
    try:
        o = S.fit_offset(rr, 0.3)
    except Exception:
        o = {"slope": float("nan"), "slope_err": float("nan")}
    res[n] = {"beta": f["slope"], "err": f["slope_err"], "chi2": f["chi2"], "dof": f["dof"], "chi2_dt": t["chi2"], "A": f["A"][n],
              "beta_offset": o["slope"], "err_offset": o["slope_err"], "n_stars": int(max(r["n"] for r in rr))}
    print(f"{n:11s} β {f['slope']:.2f} ± {f['slope_err']:.2f} (χ² {f['chi2']:.0f}/{f['dof']}, по Δt {t['chi2']:.0f}); со сдвигом {o['slope']:.2f} ± {o['slope_err']:.2f}; "
          f"A {f['A'][n]:.1f} ммаг²; звёзд в ячейке до {res[n]['n_stars']}")
b = np.array([v["beta"] for v in res.values()])
e = np.array([v["err"] for v in res.values()])
m = (b / e ** 2).sum() / (e ** -2).sum()
chi = (((b - m) / e) ** 2).sum()
res["combined"] = {"beta": float(m), "err": float((e ** -2).sum() ** -0.5), "chi2_between": float(chi), "ndof": len(b) - 1}
print(f"среднее {m:.3f} ± {(e ** -2).sum() ** -0.5:.3f}, χ² разброса {chi:.1f} на {len(b) - 1}")
json.dump(res, open(S.OUT / "sf_percloud.json", "w"), indent=1)
