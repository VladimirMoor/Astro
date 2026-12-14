"""Контроль: растёт ли со временем избыток SF у покрасневших звёзд там, где сгустков почти нет (поле на высокой
широте, «за облаком» E > 0,2, партнёры E < 0,1). Часть 15 REPORT.md: в ближних и сильно покрасневших звёздах есть
составляющая, растущая со временем и слабо зависящая от скорости; если её даёт калибровка по наблюдаемому цвету,
она должна появиться и здесь. Сравнение: избыток D(Δt) по всем звёздам (без третей) на единицу разности E
для каждого облака и для контрольного поля. Линейная SF без общей моды (sf4ms), без отсечения. Выход: sf_ctrl.json."""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402

S.CLOUD.setdefault("ctrl_hilat", ((0.0, 0.0), 150))
S.compute_sf4("ctrl_hilat", est="ms")
res = {}
for n in S.CLOUD:
    s, V, a, b = S.pairs(n, *S.FIELDS[n], match=S.MATCH)
    rows = S.cloud_cells2(n, ngroups=1, nboot=100, clip=1e9, cache="sf4ms")
    dE = float(np.median(s["ebpminrp"][a]) - np.median(s["ebpminrp"][b]))
    res[n] = {"dE": dE, "n_pairs": int(len(a)), "cells": rows}
    print(f"{n:11s} пар {len(a):6d} ΔE {dE:.2f} | D(Δt): " + " ".join(f"{r['lag']:.2f}г:{r['D']:.1f}±{r['D_err']:.1f}" for r in rows if r["bin"] >= 3)
          + " | на ΔE при ~4 г: " + " ".join(f"{r['D'] / dE:.1f}" for r in rows if r["bin"] == 8), flush=True)
json.dump(res, open(S.OUT / "sf_ctrl.json", "w"), indent=1)
