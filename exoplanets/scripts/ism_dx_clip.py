"""β по наклонам трендов (седьмая и восьмая части REPORT.md) в зависимости от порога отсечения выбросов
(двенадцатая/тринадцатая части: хвост — это пыль, отсечение занижает β).
Запуск: <python> scripts/ism_dx_clip.py [emap]  — пары по Teff и log g; emap — покраснение по карте Edenhofer.
Выход: results/ism_trends/dx_clip_teff[_emap].json."""
import json
import math
import pathlib
import sys

EMAP = "emap" in sys.argv[1:]
sys.argv = [sys.argv[0], "match=teff"] + (["emap"] if EMAP else [])
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import ism_dx_fit as F  # noqa: E402

names = list(F.CLOUD)
out = {}
for clip in (5.0, 8.0, 12.0, 20.0, 50.0, 1e9):
    rows = []
    for n in names:
        rows += F.cells(n, clip=clip, nboot=100)
    g, gf = F.fit_groups(rows), F.fit_groups(rows, floor=True)
    rec = {"fit_groups": g, "fit_groups_floor": gf}
    for ang in (90, 180):
        rr = []
        for n in names:
            (px, py), _ = F.CLOUD[n]
            r = math.radians(ang)
            rr += F.cells(n, clip=clip, nboot=50, pm_cloud=(px * math.cos(r) - py * math.sin(r), px * math.sin(r) + py * math.cos(r)))
        rec[f"rot{ang}"] = F.fit_groups(rr)
    out[clip] = rec
    print(f"clip {clip:g}: β {g['beta']:.3f} ± {g['beta_err']:.3f} χ² {g['chi2']:.1f}/{g['dof']};  с полом β {gf['beta']:.3f} ± {gf['beta_err']:.3f} "
          f"пол {gf.get('floor', float('nan')):.2f};  повёрнуто 90°: β {rec['rot90']['beta']:.2f} χ² {rec['rot90']['chi2']:.0f}, "
          f"180°: β {rec['rot180']['beta']:.2f} χ² {rec['rot180']['chi2']:.0f}", flush=True)
json.dump(out, open(F.OUT / f"dx_clip_teff{'_emap' if EMAP else ''}.json", "w"), indent=1)
