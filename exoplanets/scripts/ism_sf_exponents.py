"""Два показателя в структурной функции (тринадцатая часть REPORT.md).
Для пыли вклад зависит только от Δx = v·d·Δt, поэтому показатель по скорости (при том же интервале) и показатель по
интервалу (при той же скорости) должны совпадать. Здесь они меряются отдельно:
- β_v: в каждом (облако × интервал) своя амплитуда, общий показатель по скорости трети: D = A_(c,b)·(v/20)^(2β_v);
- β_t: разности третей (сдвиги, не зависящие от скорости, сокращаются):
  D_g − D_0 = A_c·Δt^(2β_t)·[(v_g/20)^(2β_v) − (v_0/20)^(2β_v)], g = 1, 2;
а также общий β (β_t = β_v) и прежние подгонки по Δx и Δt.
Запуск: <python> scripts/ism_sf_exponents.py — кэши sf2 (медианная SF), sf4 (медианная, без общей моды поля),
sf2ms и sf4ms (линейная SF: среднее Δm² − шум; без общей моды поля), с отсечением 8σ и без. Выход: sf_exponents.json."""
import json
import pathlib
import sys

import numpy as np
from scipy.optimize import least_squares

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402


def err_of(r, npar_dof):
    chi = float((r.fun ** 2).sum())
    dof = len(r.fun) - npar_dof
    e = np.sqrt(np.abs(np.diag(np.linalg.pinv(r.jac.T @ r.jac))) * max(chi / max(dof, 1), 1))
    return chi, dof, e


def exponents(rows, bmin=4):
    rows = [r for r in rows if r["bin"] >= bmin and r["D_err"] > 0]
    names = sorted({r["name"] for r in rows})
    out = {}
    keys = sorted({(r["name"], r["bin"]) for r in rows})
    ki = np.array([keys.index((r["name"], r["bin"])) for r in rows])
    v = np.array([r["v"] for r in rows])
    y = np.array([r["D"] for r in rows])
    e = np.array([r["D_err"] for r in rows])
    K = len(keys)
    r = least_squares(lambda p: (np.exp(p[ki]) * (v / 20) ** (2 * p[K]) - y) / e, np.r_[np.zeros(K), 0.4])
    chi, dof, er = err_of(r, K + 1)
    out["beta_v"] = {"beta": float(r.x[K]), "err": float(er[K]), "chi2": chi, "dof": dof}
    C = {(r_["name"], r_["group"], r_["bin"]): r_ for r_ in rows}
    dd = []
    for n in names:
        for b in range(bmin, S.NB):
            if all((n, g, b) in C for g in (0, 1, 2)):
                for g in (1, 2):
                    a1, a0 = C[(n, g, b)], C[(n, 0, b)]
                    dd.append((names.index(n), a1["lag"], a1["v"], a0["v"], a1["D"] - a0["D"], np.hypot(a1["D_err"], a0["D_err"])))
    dd = np.array(dd)
    ci, lag, vg, v0, yy, ee = dd[:, 0].astype(int), dd[:, 1], dd[:, 2], dd[:, 3], dd[:, 4], dd[:, 5]
    k = len(names)

    def m(p, bt, bv):
        return np.exp(p[ci]) * lag ** (2 * bt) * ((vg / 20) ** (2 * bv) - (v0 / 20) ** (2 * bv))
    lo, hi = np.r_[np.full(k, -20.0), 0.01, 0.01], np.r_[np.full(k, 20.0), 2.0, 2.0]
    r1 = least_squares(lambda p: (m(p, p[k], p[k]) - yy) / ee, np.r_[np.zeros(k), 0.4], bounds=(lo[:-1], hi[:-1]))
    chi, dof, er = err_of(r1, k + 1)
    out["diff_common"] = {"beta": float(r1.x[k]), "err": float(er[k]), "chi2": chi, "dof": dof}
    r2 = least_squares(lambda p: (m(p, p[k], p[k + 1]) - yy) / ee, np.r_[np.zeros(k), 0.4, 0.4], bounds=(lo, hi))
    chi, dof, er = err_of(r2, k + 2)
    out["diff_separate"] = {"beta_t": float(r2.x[k]), "err_t": float(er[k]), "beta_v": float(r2.x[k + 1]), "err_v": float(er[k + 1]),
                            "chi2": chi, "dof": dof}
    return out


if __name__ == "__main__":
    res = {}
    for cache in ("sf2", "sf4", "sf2ms", "sf4ms"):
        for clip in (8.0, 1e9):
            rows = []
            for n in S.CLOUD:
                rows += S.cloud_cells2(n, nboot=100, clip=clip, cache=cache)
            r = exponents(rows)
            r["fit_dx"], r["fit_dt"], r["fit_offset"] = S.fit(rows, "dx", 15.0, 0.3), S.fit(rows, "lag", 1.0, 0.3), S.fit_offset(rows, 0.3)
            key = f"{cache}_clip{clip:g}"
            res[key] = r
            ds = r["diff_separate"]
            print(f"{key:18s} β_v {r['beta_v']['beta']:.3f} ± {r['beta_v']['err']:.3f} | разности: общий {r['diff_common']['beta']:.3f} ± {r['diff_common']['err']:.3f} "
                  f"(χ² {r['diff_common']['chi2']:.0f}/{r['diff_common']['dof']}), β_t {ds['beta_t']:.3f} ± {ds['err_t']:.3f}, β_v {ds['beta_v']:.3f} ± {ds['err_v']:.3f} "
                  f"(χ² {ds['chi2']:.0f}/{ds['dof']}) | по Δx {r['fit_dx']['slope']:.3f} χ² {r['fit_dx']['chi2']:.0f}, по Δt χ² {r['fit_dt']['chi2']:.0f}, "
                  f"со сдвигом {r['fit_offset']['slope']:.3f} ± {r['fit_offset']['slope_err']:.3f}", flush=True)
    json.dump(res, open(S.OUT / "sf_exponents.json", "w"), indent=1)
