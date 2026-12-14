"""Пила в поле без облака и в тучах Большой Медведицы (часть 22 REPORT.md). Регрессия пилы отдельных звёзд
(полгода − соседние целые годы, кэш annual) по наблюдаемому цвету, E и G — для всех звёзд пар каждого поля.
В контрольном поле высоких широт (ctrl_hilat) пыли на масштабах а.е. практически нет: там виден только цветовой член.
Выход: sf_annual_ctrl.json."""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402
import ism_sf_annual as AN  # noqa: E402

S.CLOUD.setdefault("ctrl_hilat", ((0.0, 0.0), 150))
S.CLOUD["uma_mbm"] = ((-23.5, -24.7), 110)


def per_star(n):
    s, V, a, b = S.pairs(n, *S.FIELDS[n], match=S.MATCH)
    z = np.load(S.CACHE / f"{n}_annual.npz")
    o = np.argsort(z["source_id"])
    zid, R = z["source_id"][o], z["r"][o][:, :, 0]
    ix = np.unique(np.r_[a, b])
    j = np.clip(np.searchsorted(zid, s["source_id"][ix]), 0, len(zid) - 1)
    ok = zid[j] == s["source_id"][ix]
    RR, ix = R[j[ok]], ix[ok]
    saw = (RR[:, 4] - (RR[:, 2] + RR[:, 6]) / 2 + RR[:, 8] - (RR[:, 6] + RR[:, 10]) / 2) / 2
    behind = np.isin(ix, a)
    return saw, s["bp_rp"][ix], s["ebpminrp"][ix], s["phot_g_mean_mag"][ix], behind


def regress(saw, c, e, g, rng):
    m = np.isfinite(saw) & np.isfinite(c) & np.isfinite(e) & np.isfinite(g)
    saw, c, e, g = saw[m], c[m], e[m], g[m]
    lo, hi = np.percentile(saw, [1, 99])
    k = (saw > lo) & (saw < hi)
    D = np.c_[np.ones(k.sum()), c[k] - 1.4, e[k] - 0.5, g[k] - 16]
    y = saw[k]
    b = np.linalg.lstsq(D, y, rcond=None)[0]
    bs = [np.linalg.lstsq(D[r], y[r], rcond=None)[0] for r in (rng.integers(0, len(y), len(y)) for _ in range(200))]
    return b, np.std(bs, 0), int(k.sum())


if __name__ == "__main__":
    rng = np.random.default_rng(9)
    res = {}
    for n in ("ctrl_hilat", "uma_mbm"):
        AN.compute(n)
        saw, c, e, g, behind = per_star(n)
        b, eb, N = regress(saw, c, e, g, rng)
        q = lambda m: [float(np.nanmean(np.clip(saw[m], *np.nanpercentile(saw, [1, 99])))), float(np.nanstd(saw[m]) / np.sqrt(np.isfinite(saw[m]).sum()))]
        res[n] = {"coef": b.tolist(), "err": eb.tolist(), "n": N, "behind": q(behind), "partner": q(~behind)}
        print(f"{n:11s} n={N}: цвет {b[1]:+.2f}±{eb[1]:.2f}, E {b[2]:+.2f}±{eb[2]:.2f}, G {b[3]:+.3f}±{eb[3]:.3f}; "
              f"пила «за облаком» {res[n]['behind'][0]:+.2f}±{res[n]['behind'][1]:.2f}, партнёры {res[n]['partner'][0]:+.2f}±{res[n]['partner'][1]:.2f}", flush=True)
    json.dump(res, open(S.OUT / "sf_annual_ctrl.json", "w"), indent=1)
