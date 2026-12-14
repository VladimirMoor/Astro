"""Тучи Большой Медведицы MBM 27–29 (часть 20 REPORT.md): полупрозрачные облака на высокой широте; поле MBM 28 —
второе поле Thoraval, Boissé & Stark 1996 (их предел σ(A_V) < 0,0075 маг на 7,5 а.е. за 2 года).
Молодых звёзд нет, поэтому движение облака взято как отражение движения Солнца для точки, покоящейся относительно
местного стандарта покоя (так для семи облаков получается движение молодых звёзд с точностью 3–6 сд/год);
расстояние 110 пк. Пары: «за облаком» E > 0,25, без пыли E < 0,1, d > 400 пк; линейная SF без общей моды, без отсечения.
Сравнение с плотными облаками в долях: σ(A_G)/A_G при 15 а.е. = √A / (1,9·ΔE), ΔE — разность медиан E в парах.
Выход: sf_uma.json."""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402
import ism_sf_exponents as E  # noqa: E402

S.CLOUD["uma_mbm"] = ((-23.5, -24.7), 110)
res = {}
rows = S.cloud_cells2("uma_mbm", nboot=100, clip=1e9, cache="sf4ms")
res["cells"] = rows
for k in range(S.NB):
    rr = [r for r in rows if r["bin"] == k]
    if rr:
        print(f"бин {k} лаг {rr[0]['lag']:.2f}: " + "  ".join(f"треть {r['group']} Δx {r['dx']:.1f} а.е. D {r['D']:.2f} ± {r['D_err']:.2f}" for r in rr), flush=True)
fx, ft = S.fit(rows, "dx", 15.0, 0.3), S.fit(rows, "lag", 1.0, 0.3)
res["fit_dx"], res["fit_dt"] = fx, ft
print(f"по Δx: β {fx['slope']:.2f} ± {fx['slope_err']:.2f}, χ² {fx['chi2']:.1f}/{fx['dof']}, A {fx['A']['uma_mbm']:.2f}; по Δt: χ² {ft['chi2']:.1f}", flush=True)
for rot in (90, 180):
    f = S.fit(S.cloud_cells2("uma_mbm", nboot=50, clip=1e9, cache="sf4ms", rot=rot), "dx", 15.0, 0.3)
    res[f"rot{rot}"] = f
    print(f"движение повёрнуто на {rot}°: χ² {f['chi2']:.1f}", flush=True)
# доли: σ(A_G)/A_G при 15 а.е. для всех облаков
fin = json.load(open(S.OUT / "sf_final.json"))["fit_dx_lag0.3"]["A"]
fin["uma_mbm"] = fx["A"]["uma_mbm"]
frac = {}
for n in fin:
    s, V, a, b = S.pairs(n, *S.FIELDS[n], match=S.MATCH)
    dE = float(np.median(s["ebpminrp"][a]) - np.median(s["ebpminrp"][b]))
    frac[n] = {"A": fin[n], "dE": dE, "frac_15au": float(np.sqrt(max(fin[n], 0)) / (1.9 * dE * 1e3))}
    print(f"{n:11s} A {fin[n]:6.2f} ммаг², ΔE {dE:.2f}, σ(A_G)/A_G при 15 а.е. {100 * frac[n]['frac_15au']:.2f}%", flush=True)
res["frac"] = frac
# прямое сравнение с Thoraval: σ(ΔA_V) на 7,5 а.е.; A_V ≈ A_G / 0,79 (A_G/A_V для звезды G-типа)
A75 = fx["A"]["uma_mbm"] * (7.5 / 15) ** (2 * fx["slope"])
res["thoraval_7p5au"] = {"rms_dAG_mmag": float(np.sqrt(max(A75, 0))), "rms_dAV_mmag": float(np.sqrt(max(A75, 0)) / 0.79),
                         "rms_dAV_frac_of_AV0.85": float(np.sqrt(max(A75, 0)) / 0.79 / 850),
                         "note": "rms разности двух эпох = √SF; Thoraval: σ(A_V) < 7,5 ммаг (1σ), 0,83% от A_V"}
print("на 7,5 а.е.:", res["thoraval_7p5au"], flush=True)
json.dump(res, open(S.OUT / "sf_uma.json", "w"), indent=1)
