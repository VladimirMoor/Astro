"""Анизотропия относительно магнитного поля (шестнадцатая часть REPORT.md).
В магнитной турбулентности сгустки вытянуты вдоль поля, поэтому при том же сдвиге луча Δx колонка пыли должна
меняться сильнее при движении ПОПЕРЁК поля, чем вдоль. Поле на небе — по поляризации пыли Planck (scripts/ism_planck.py),
направление сдвига — относительное движение звезды и облака (μ − μ_облака; на интервалах ≥ 0,3 года оно даёт основную
часть Δx). Угол φ между ними (0…90°): «вдоль» φ < 30°, «поперёк» φ > 60°.
Подгонка: D = A_(облако, ориентация)·(Δx/15)^(2β), общий β, лаги ≥ 0,3 года; отношение амплитуд поперёк/вдоль.
Линейная SF без общей моды (sf4ms), без отсечения. Нулевые тесты: случайная перестановка углов поля между звёздами
облака; угол относительно галактической плоскости вместо поля.
Выход: sf_bfield.json."""
import json
import pathlib
import sys

import numpy as np
from scipy.optimize import least_squares

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402

SNR_MIN = 5.0


def load_b(name):
    z = np.load(S.CACHE / f"{name}_planck.npz")
    o = np.argsort(z["source_id"])
    return z["source_id"][o], z["B_pa"][o], z["snrP"][o]


def angle_sel(name, lo, hi, mode="B", seed=0):
    zid, bpa, snr = load_b(name)
    (px, py), dc = S.CLOUD[name]

    def f(s, a, b):
        j = np.clip(np.searchsorted(zid, s["source_id"][a]), 0, len(zid) - 1)
        okj = zid[j] == s["source_id"][a]
        B = np.where(okj, bpa[j], np.nan)
        good = okj & (snr[j] > SNR_MIN) & np.isfinite(B)
        if mode == "shuffle":
            rng = np.random.default_rng(seed)
            B = B.copy()
            B[good] = rng.permutation(B[good])
        elif mode == "gal":
            from ism_planck import gal_pa
            B = np.mod(gal_pa(s["ra"][a], s["dec"][a])[0] + 90.0, 180.0)  # направление вдоль галактической плоскости
        mpa = np.degrees(np.arctan2(s["pmra"][a] - px, s["pmdec"][a] - py))
        phi = np.abs(np.mod(mpa - B + 90.0, 180.0) - 90.0)
        return good & (phi >= lo) & (phi < hi)
    return f


def fit_aniso(rows):
    rr = [r for r in rows if r["lag"] >= 0.3 and r["D_err"] > 0]
    keys = sorted({(r["name"], r["orient"]) for r in rr})
    ki = np.array([keys.index((r["name"], r["orient"])) for r in rr])
    x = np.array([r["dx"] for r in rr])
    D = np.array([r["D"] for r in rr])
    e = np.array([r["D_err"] for r in rr])
    K = len(keys)
    res = least_squares(lambda p: (np.exp(p[ki]) * (x / 15) ** (2 * p[K]) - D) / e, np.r_[np.zeros(K), 0.4])
    chi = float((res.fun ** 2).sum())
    dof = len(D) - K - 1
    cov = np.linalg.pinv(res.jac.T @ res.jac) * max(chi / dof, 1)
    out = {"beta": float(res.x[K]), "beta_err": float(np.sqrt(cov[K, K])), "chi2": chi, "dof": dof, "ratio": {}}
    lr, lw = [], []
    for n in sorted({k[0] for k in keys}):
        if (n, "perp") in keys and (n, "par") in keys:
            i, j = keys.index((n, "perp")), keys.index((n, "par"))
            d = res.x[i] - res.x[j]
            de = np.sqrt(cov[i, i] + cov[j, j] - 2 * cov[i, j])
            out["ratio"][n] = {"ratio": float(np.exp(d)), "lnratio": float(d), "err": float(de)}
            lr.append(d)
            lw.append(de ** -2)
    lr, lw = np.array(lr), np.array(lw)
    m = float((lr * lw).sum() / lw.sum())
    me = float(lw.sum() ** -0.5)
    chi_c = float(((lr - m) ** 2 * lw).sum())
    out["mean"] = {"ratio": float(np.exp(m)), "lnratio": m, "err": me * max(np.sqrt(chi_c / max(len(lr) - 1, 1)), 1), "chi2_between": chi_c}
    return out


def run(mode="B", seed=0):
    rows = []
    for n in S.CLOUD:
        for lab, lo, hi in (("par", 0, 30), ("perp", 60, 90.01)):
            rr = S.cloud_cells2(n, nboot=60, clip=1e9, cache="sf4ms", sel=angle_sel(n, lo, hi, mode, seed))
            for r in rr:
                r["orient"] = lab
            rows += rr
    return fit_aniso(rows), rows


if __name__ == "__main__":
    res = {}
    r, rows = run("B")
    res["B"] = r
    res["cells_B"] = rows
    print("поле Planck: поперёк/вдоль " + ", ".join(f"{n} {v['ratio']:.2f} (ln {v['lnratio']:+.2f} ± {v['err']:.2f})" for n, v in r["ratio"].items())
          + f" | среднее {r['mean']['ratio']:.3f} (ln {r['mean']['lnratio']:+.3f} ± {r['mean']['err']:.3f}, χ² между облаками {r['mean']['chi2_between']:.1f}) | β {r['beta']:.3f}", flush=True)
    r, _ = run("gal")
    res["gal"] = r
    print(f"галактическая плоскость вместо поля: среднее {r['mean']['ratio']:.3f} (ln {r['mean']['lnratio']:+.3f} ± {r['mean']['err']:.3f})", flush=True)
    sh = []
    for sd in range(10):
        r, _ = run("shuffle", sd)
        sh.append(r["mean"]["lnratio"])
        print(f"перемешанные углы {sd}: ln {r['mean']['lnratio']:+.3f} ± {r['mean']['err']:.3f}", flush=True)
    res["shuffle_ln"] = sh
    json.dump(res, open(S.OUT / "sf_bfield.json", "w"), indent=1)
