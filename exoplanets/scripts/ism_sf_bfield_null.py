"""Нулевое распределение отношения поперёк/вдоль по каждому облаку: 40 перестановок углов поля между звёздами облака
(дополнение к ism_sf_bfield.py: ошибки подгонки занижены, потому что вклад клочковатой пыли дают немногие звёзды).
Выход: sf_bfield_null.json."""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402
import ism_sf_bfield as B  # noqa: E402

NS = 40
obs = json.load(open(S.OUT / "sf_bfield.json"))["B"]["ratio"]
res = {}
for n in obs:
    vals = []
    for sd in range(NS):
        rows = []
        for lab, lo, hi in (("par", 0, 30), ("perp", 60, 90.01)):
            rr = S.cloud_cells2(n, nboot=30, clip=1e9, cache="sf4ms", sel=B.angle_sel(n, lo, hi, "shuffle", 100 + sd))
            for r in rr:
                r["orient"] = lab
            rows += rr
        try:
            vals.append(B.fit_aniso(rows)["ratio"][n]["lnratio"])
        except Exception:
            pass
    vals = np.array(vals)
    o = obs[n]["lnratio"]
    p = float((np.abs(vals - np.median(vals)) >= abs(o - np.median(vals))).mean())
    res[n] = {"obs": o, "null_median": float(np.median(vals)), "null_sd": float(vals.std()), "p_two_sided": p, "null": vals.tolist()}
    print(f"{n:11s} наблюдается ln {o:+.3f}; перестановки: медиана {np.median(vals):+.3f}, разброс {vals.std():.3f}; "
          f"z {(o - np.median(vals)) / vals.std():+.1f}; p {p:.3f}", flush=True)
z = np.array([(v["obs"] - v["null_median"]) / v["null_sd"] for v in res.values()])
w = np.array([v["null_sd"] ** -2 for v in res.values()])
m = sum((v["obs"] - v["null_median"]) * v["null_sd"] ** -2 for v in res.values()) / w.sum()
res["combined"] = {"ln_excess": float(m), "err": float(w.sum() ** -0.5), "chi2_between": float(((z - (m * np.sqrt(w))) ** 2).sum())}
print(f"вместе: ln поперёк/вдоль сверх нуля {m:+.3f} ± {w.sum() ** -0.5:.3f}", flush=True)
json.dump(res, open(S.OUT / "sf_bfield_null.json", "w"), indent=1)
