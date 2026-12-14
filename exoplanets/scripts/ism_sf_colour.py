"""Цвет вклада пыли во времени (десятая часть REPORT.md): отношения избытков Cov(ΔBP,ΔG)/Var(ΔG) и Cov(ΔRP,ΔG)/Var(ΔG)
у звёзд за облаками, по интервалам и отдельно для части, растущей со скоростью звезды (сдвигом луча), и для части,
от скорости не зависящей. Вход: results/ism_trends/sf_colour_cells.json (scripts/ism_sf.py sf3 + colour),
параметры пылевой кривой — sf_plx.json. Выход: sf_colour.json."""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from ism_sf import fit as fit_g, fit_offset  # noqa: E402

OUT = ROOT / "results" / "ism_trends"
SUF = sys.argv[1] if len(sys.argv) > 1 else ""  # "" — исходные кривые; "4", "4g" — без общей моды поля (по цвету; по цвету и G)
cells = [c for c in json.load(open(OUT / f"sf_colour_cells{SUF}.json"))["cells"] if c["lag"] >= 0.1]
fit = json.load(open(OUT / "sf_plx.json"))["plx"]["fit_dx_lag0.1"]
MODELS = {"пыль (закон поглощения Gaia)": (1.33, 0.75), "нагрев/остывание": (1.18, 0.80), "горячие факелы κ = 1,1": (1.23, 0.76),
          "холодные пятна κ = 0,9": (1.14, 0.83), "серое изменение": (1.00, 1.00)}
D = np.array([c["D"] for c in cells])  # G, BP·G, RP·G, BP·RP
C = np.array([c["cov"] for c in cells])
lag = np.array([c["lag"] for c in cells])
w = np.array([fit["A"][c["name"]] * (c["dx"] / 15) ** (2 * fit["slope"]) for c in cells])  # пылевая кривая по G
key = [(c["name"], c["bin"]) for c in cells]


def ratio(m, col):
    """Отношение избытков col/G по ячейкам m с учётом ошибок обеих величин (итерации с эффективной дисперсией)."""
    x, y = D[m, 0], D[m, col]
    vx, vy, cxy = C[m, 0, 0], C[m, col, col], C[m, 0, col]
    r = np.sum(x * y) / np.sum(x * x)
    for _ in range(20):
        s2 = vy + r * r * vx - 2 * r * cxy
        r = np.sum(x * y / s2) / np.sum(x * x / s2)
    s2 = vy + r * r * vx - 2 * r * cxy
    err = 1 / np.sqrt(np.sum(x * x / s2))
    chi = float(np.sum((y - r * x) ** 2 / s2))
    return float(r), float(err * np.sqrt(max(chi / max(m.sum() - 1, 1), 1)))


def split(col):
    """D_col = r_скор·w + o_(облако, интервал); D_G = 1·w + o_G. r_скор — цвет части, растущей со сдвигом луча;
    цвет постоянной части — отношение o_col/o_G."""
    ks = sorted(set(key))
    ki = np.array([ks.index(k) for k in key])
    out = {}
    for c in (0, col):
        A = np.zeros((len(cells), 1 + len(ks)))
        A[:, 0] = w
        A[np.arange(len(cells)), 1 + ki] = 1
        sw = 1 / np.sqrt(C[:, c, c])
        sol, *_ = np.linalg.lstsq(A * sw[:, None], D[:, c] * sw, rcond=None)
        cov = np.linalg.pinv((A * sw[:, None]).T @ (A * sw[:, None]))
        out[c] = (sol, cov)
    sG, sX = out[0][0], out[col][0]
    r_speed = sX[0] / sG[0]
    e_speed = abs(r_speed) * np.hypot(np.sqrt(out[col][1][0, 0]) / sX[0], np.sqrt(out[0][1][0, 0]) / sG[0])
    oG, oX = sG[1:], sX[1:]
    eG, eX = np.sqrt(np.diag(out[0][1])[1:]), np.sqrt(np.diag(out[col][1])[1:])
    r = np.sum(oG * oX) / np.sum(oG * oG)
    for _ in range(20):
        s2 = eX ** 2 + r * r * eG ** 2
        r = np.sum(oG * oX / s2) / np.sum(oG * oG / s2)
    e_off = 1 / np.sqrt(np.sum(oG * oG / (eX ** 2 + r * r * eG ** 2)))
    return {"speed_part": [float(r_speed), float(e_speed)], "offset_part": [float(r), float(e_off)],
            "G_speed_scale": float(sG[0]), "offset_G_median": float(np.median(oG))}


res = {"all_lag_ge_0.3": {}, "by_lag": [], "split": {}}
m = lag >= 0.3
for col, nm in ((1, "BP/G"), (2, "RP/G")):
    res["all_lag_ge_0.3"][nm] = ratio(m, col)
    res["split"][nm] = split(col)
for b in sorted({c["bin"] for c in cells}):
    mb = np.array([c["bin"] == b for c in cells])
    res["by_lag"].append({"bin": b, "lag": float(np.median(lag[mb])), "BP/G": ratio(mb, 1), "RP/G": ratio(mb, 2),
                          "n": int(mb.sum())})


def chi2(rb, rr, obs):
    (b, eb), (r, er) = obs
    return float(((b - rb) / eb) ** 2 + ((r - rr) / er) ** 2)


for part, obs in (("все интервалы ≥ 0,3 г", (res["all_lag_ge_0.3"]["BP/G"], res["all_lag_ge_0.3"]["RP/G"])),
                  ("часть, растущая со сдвигом луча", (res["split"]["BP/G"]["speed_part"], res["split"]["RP/G"]["speed_part"])),
                  ("часть, не зависящая от скорости", (res["split"]["BP/G"]["offset_part"], res["split"]["RP/G"]["offset_part"]))):
    res.setdefault("models", {})[part] = {k: chi2(*v, obs) for k, v in MODELS.items()}
    print(f"{part}: BP/G {obs[0][0]:.3f} ± {obs[0][1]:.3f}  RP/G {obs[1][0]:.3f} ± {obs[1][1]:.3f}   χ²: "
          + ", ".join(f"{k.split(' (')[0]} {v:.1f}" for k, v in res["models"][part].items()))
for r in res["by_lag"]:
    print(f"  лаг {r['lag']:.2f} г: BP/G {r['BP/G'][0]:.3f} ± {r['BP/G'][1]:.3f}   RP/G {r['RP/G'][0]:.3f} ± {r['RP/G'][1]:.3f}")
print("масштаб G скоростной части (должен быть ~1):", res["split"]["BP/G"]["G_speed_scale"], " медианный сдвиг G:", res["split"]["BP/G"]["offset_G_median"])
rows = [{"name": c["name"], "bin": c["bin"], "lag": c["lag"], "dx": c["dx"], "D": c["D"][0], "D_err": float(np.sqrt(c["cov"][0][0]))}
        for c in cells]
res["G_fit_dx_lag0.3"] = fit_g(rows, "dx", 15.0, 0.3)
res["G_fit_dt_lag0.3"] = fit_g(rows, "lag", 1.0, 0.3)
res["G_fit_offset"] = fit_offset(rows, 0.3)
for k in ("G_fit_dx_lag0.3", "G_fit_dt_lag0.3", "G_fit_offset"):
    f = res[k]
    print(f"{k}: наклон {f['slope']:.3f} ± {f['slope_err']:.3f}  χ² {f['chi2']:.1f}/{f['dof']}" + (f"  медианный сдвиг {f['offset_median']:.2f}" if "offset_median" in f else ""))
json.dump(res, open(OUT / f"sf_colour{SUF}.json", "w"), indent=1)
