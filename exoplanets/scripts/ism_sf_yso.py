"""Связана ли составляющая, не зависящая от скорости, с молодыми звёздами (часть 24 REPORT.md).
Поле каждого облака делится на 4 сектора по углу вокруг медианного положения звёзд за облаком. Для сектора:
- Δχ²_σ = χ²(σ = 0) − min χ²(σ) — сила составляющей (как в ism_sf_sigma.py);
- плотность попутчиков облака — звёзд из эпохального списка поля (src) с параллаксом в пределах ×(0,8–1,25)
  от облака, parallax_over_error > 10 и движением в пределах 3 сд/год от облака: кандидаты в молодые звёзды;
  нормировка — на число звёзд за облаком в секторе (та же площадь, та же глубина выборки).
Ранговая корреляция по всем секторам. Выход: sf_yso.json."""
import json
import pathlib
import sys

import numpy as np
from scipy.stats import spearmanr

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402

SIG = [0, 2.5, 5, 10, 20, 30, 40, 60]


def sector(cx, cy, k):
    def ang(ra, dec):
        return np.arctan2(dec - cy, (ra - cx) * np.cos(np.radians(cy))) % (2 * np.pi)

    def f(s, a, b):
        t = ang(s["ra"][a], s["dec"][a])
        return (t >= k * np.pi / 2) & (t < (k + 1) * np.pi / 2)
    return f, ang


if __name__ == "__main__":
    rows_out = []
    for n in S.CLOUD:
        (px, py), dc = S.CLOUD[n]
        s, V, a, b = S.pairs(n, *S.FIELDS[n], match=S.MATCH)
        cx, cy = np.median(s["ra"][a]), np.median(s["dec"][a])
        src = dict(np.load(S.CACHE / f"{n}_src.npz", allow_pickle=True))
        p0 = 1000 / dc
        mem = (src["parallax"] > 0.8 * p0) & (src["parallax"] < 1.25 * p0) & (src["parallax_over_error"] > 10) & \
              (np.hypot(src["pmra"] - px, src["pmdec"] - py) < 3)
        for k in range(4):
            sel, ang = sector(cx, cy, k)
            m = sel(s, a, b)
            t = ang(src["ra"][mem], src["dec"][mem])
            nm = int(((t >= k * np.pi / 2) & (t < (k + 1) * np.pi / 2)).sum())
            if m.sum() < 150:  # мало пар — ячеек не хватает для подгонки
                continue
            ch = [S.fit(S.cloud_cells2(n, nboot=40, clip=1e9, cache="sf4ms", sig_pm=sg, sel=sel), "dx", 15.0, 0.3)["chi2"] for sg in SIG]
            r = {"cloud": n, "sector": k, "pairs": int(m.sum()), "members": nm, "member_density": nm / max(m.sum(), 1) * 1000,
                 "dchi_sig": float(ch[0] - min(ch)), "sig_best_kms": SIG[int(np.argmin(ch))] * 4.74 * dc / 1000}
            rows_out.append(r)
            print(f"{n:11s} сектор {k}: пар {r['pairs']:5d}, попутчиков {nm:4d} ({r['member_density']:.1f} на 1000 пар), Δχ²_σ {r['dchi_sig']:5.1f}, σ {r['sig_best_kms']:.0f} км/с", flush=True)
    x = np.array([r["member_density"] for r in rows_out])
    y = np.array([r["dchi_sig"] for r in rows_out])
    rho, p = spearmanr(x, y)
    ok = np.array([r["pairs"] >= 300 for r in rows_out])
    rho2, p2 = spearmanr(x[ok], y[ok])
    print(f"Спирмен: ρ = {rho:.2f} (p = {p:.3f}), по секторам с ≥ 300 пар: ρ = {rho2:.2f} (p = {p2:.3f}, n = {ok.sum()})")
    json.dump({"sectors": rows_out, "spearman": [rho, p], "spearman_300": [rho2, p2]}, open(S.OUT / "sf_yso.json", "w"), indent=1)
