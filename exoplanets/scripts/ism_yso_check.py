"""Молодые звёзды (YSO) в выборках за облаками (одиннадцатая часть REPORT.md).
1. Кандидаты YSO Gaia DR4 (таблица Variability/VariYso, файлы регионов наших полей с CDN, data/gaia_bulk/VariYso/):
   сколько их среди звёзд полей, какой у них флаг переменности и сколько попало в пары.
2. Возможные члены облака: параллакс в пределах 3σ от параллакса облака; звёзды, движущиеся вместе с облаком
   (|μ − μ_облака| < 4 мсд/год). Пересчёт β структурной функции (с движением Gaia) без них.
Выход: results/ism_trends/yso_check.json."""
import json
import pathlib
import sys

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402
from ism_colour_trends import OUT, load_joined  # noqa: E402

yso = pa.concat_tables([pq.read_table(f, columns=["source_id"]) for f in sorted((ROOT / "data/gaia_bulk/VariYso").glob("*.parquet"))])
yso = np.unique(yso.column("source_id").to_numpy().astype(np.int64))
res = {"yso_in_regions": int(len(yso)), "clouds": {}}
orig = S.pairs
for n in S.CLOUD:
    s, _ = load_joined(n)
    m = np.isin(s["source_id"], yso)
    ss, V, a, b = orig(n, *S.FIELDS[n], match=S.MATCH)
    (px, py), dc = S.CLOUD[n]
    err = ss["parallax"][a] / ss["parallax_over_error"][a]
    near = np.abs(ss["parallax"][a] - 1000 / dc) < 3 * err
    com = np.hypot(ss["pmra"][a] - px, ss["pmdec"][a] - py) < 4
    res["clouds"][n] = {"stars": int(len(m)), "yso": int(m.sum()), "yso_flag_variable": int((m & (s["var"] == "VARIABLE")).sum()),
                        "yso_behind_dmin": int((m & (s["dist"] > S.FIELDS[n][2])).sum()), "pairs": int(len(a)),
                        "yso_in_pairs": int(np.isin(ss["source_id"][np.r_[a, b]], yso).sum()),
                        "parallax_as_cloud": int(near.sum()), "comoving": int(com.sum())}
    print(n, res["clouds"][n], flush=True)


def no_members(name, *a, **k):
    s, V, A, B = orig(name, *a, **k)
    (px, py), dc = S.CLOUD[name]

    def bad(ix):
        err = s["parallax"][ix] / s["parallax_over_error"][ix]
        return (np.abs(s["parallax"][ix] - 1000 / dc) < 3 * err) | (np.hypot(s["pmra"][ix] - px, s["pmdec"][ix] - py) < 4)
    keep = ~(bad(A) | bad(B))
    return s, V, A[keep], B[keep]


S.pairs = no_members
rows = []
for n in S.CLOUD:
    rows += S.cloud_cells2(n, nboot=100)
S.pairs = orig
res["fit_no_members_dx_lag0.3"] = S.fit(rows, "dx", 15.0, 0.3)
res["fit_no_members_offset"] = S.fit_offset(rows, 0.3)
for k in ("fit_no_members_dx_lag0.3", "fit_no_members_offset"):
    f = res[k]
    print(k, f"β {f['slope']:.3f} ± {f['slope_err']:.3f}  χ² {f['chi2']:.1f}/{f['dof']}")
json.dump(res, open(OUT / "yso_check.json", "w"), indent=1)
