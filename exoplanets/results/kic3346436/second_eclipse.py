"""KIC 3346436: is there a second eclipse where the Gaia DR4 orbit puts the other conjunction?

Gaia DR4 nss_two_body_orbit: P = 938.6 +- 10.2 d, e = 0.561 +- 0.076, omega = 309.5 +- 7.9 deg, i = 92.0 +- 2.3.
Taking the Kepler eclipse at BKJD 996.33 as one conjunction, the other one follows from e, omega and P alone
(no t_periastron convention needed): 241 +- 48 d later (1238 +- 48) or 697 d earlier (299 +- 48, the
previous cycle). Box search (depth, S/N) over 10-60 h durations on the PDCSAP flux, local linear baseline
of +-1.5 durations on each side; noise from the same statistic over the whole light curve.
"""
import sys, json
import numpy as np
sys.path.insert(0, "../..")
from ttv.lightcurve import load_kepler

lc = load_kepler(3346436)
t, f = np.asarray(lc["time"], float), np.asarray(lc["flux"], float)
ok = np.isfinite(t) & np.isfinite(f); t, f = t[ok], f[ok]
cad = 0.0204

def box(tc, dur):
    inn = np.abs(t - tc) < dur / 2
    side = (np.abs(t - tc) >= dur / 2 + 0.1) & (np.abs(t - tc) < 2 * dur)
    if inn.sum() < 0.7 * dur / cad or side.sum() < 1.5 * dur / cad:
        return np.nan
    p = np.polyfit(t[side] - tc, f[side], 1)
    return np.polyval(p, 0) - np.mean(f[inn])   # positive = dip

out = {}
grid_all = np.arange(t.min() + 3, t.max() - 3, 0.25)
for dur_h in (10, 20, 30, 45, 60):
    dur = dur_h / 24
    d_all = np.array([box(x, dur) for x in grid_all])
    good = np.isfinite(d_all) & (np.abs(grid_all - 996.33) > 3)
    sig = 1.4826 * np.median(np.abs(d_all[good] - np.median(d_all[good])))
    res = {"noise_ppm": round(sig * 1e6, 1)}
    for name, lo, hi in (("after_1238", 1238 - 100, 1238 + 100), ("before_299", 299 - 100, 299 + 100), ("alt_755", 755 - 100, 755 + 100)):
        m = good & (grid_all > lo) & (grid_all < hi)
        cover = m.sum() / ((hi - lo) / 0.25)
        if m.sum():
            i = np.nanargmax(d_all[m]); best_t = grid_all[m][i]; best = d_all[m][i]
            res[name] = dict(coverage=round(float(cover), 2), best_t=round(float(best_t), 2),
                             best_depth_ppm=round(best * 1e6), snr=round(best / sig, 1),
                             global_rank=int(np.sum(d_all[good] >= best)))
        else:
            res[name] = dict(coverage=0.0)
    res["primary_996_depth_ppm"] = round(box(996.33, dur) * 1e6)
    res["n_global_above_5sigma"] = int(np.sum(d_all[good] > 5 * sig))
    out[f"{dur_h}h"] = res
    print(dur_h, "h:", json.dumps(res))
json.dump(out, open("second_eclipse.json", "w"), indent=1)
