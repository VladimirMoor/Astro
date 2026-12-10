"""KOI-190: duration of the stacked TESS eclipses (2024, SPOC 2-min, sectors 74/80/81) relative to the Kepler template.

Each sector is aligned on its measured timing offset (tess_sectors.csv); the Kepler template is fitted with a free
depth scale, duration stretch and shift. A tilt of the inner orbit by the third body would change the impact
parameter (b = 0.82, a/R = 14.9) and so the duration.

    .venv/bin/python scripts/koi190_tess_duration.py
"""
import sys, json, glob, numpy as np, pandas as pd
ROOT = __import__("pathlib").Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from astropy.io import fits
from scipy.optimize import least_squares
from ttv import BKJD_OFFSET, BTJD_OFFSET
from ttv.lightcurve import flatten
from ttv.model import TransitTemplate
D = str(ROOT / "results/fp_ss_shallow/K00190.01") + "/"
s = json.load(open(D + "summary.json")); tp = s["template"]; P, T0 = s["period"], s["t0_bkjd"]
sec = pd.read_csv(D + "tess_sectors.csv")
dt_all, f_all, e_all = [], [], []
for f in sorted(glob.glob(str(ROOT) + "/data/tess/mastDownload/TESS/*120317595*/*.fits")):
    d = fits.getdata(f, 1); h = fits.getheader(f)
    ok = (d["QUALITY"] == 0) & np.isfinite(d["PDCSAP_FLUX"])
    t = d["TIME"][ok] + BTJD_OFFSET - BKJD_OFFSET; fl = d["PDCSAP_FLUX"][ok]; fl = fl / np.nanmedian(fl)
    ff = flatten(t, fl, window_days=1.0, cadence=120 / 86400)
    row = sec[sec.sector == f"TESS Sector {h['SECTOR']}"].iloc[0]
    ep = np.round((t - T0) / P); dt = t - (T0 + P * ep) - row.offset
    m = np.abs(dt) < 0.5
    dt_all.append(dt[m]); f_all.append(ff[m])
dt = np.concatenate(dt_all); fl = np.concatenate(f_all)
print("points in window", len(dt))
for name, exp in [("TESS", 120 / 86400)]:
    tmpl = TransitTemplate(P, tp["rp"], tp["a"], tp["b"], exp_time=exp)
    def res(q):
        depth_scale, stretch, shift = q
        return (1 - depth_scale * (1 - tmpl(dt - shift, stretch))) - fl
    r = least_squares(res, [1.0, 1.0, 0.0], bounds=([0.2, 0.4, -0.05], [3, 2.5, 0.05]))
    J = r.jac; sig = np.std(r.fun); cov = np.linalg.inv(J.T @ J) * sig**2
    print(name, "depth_scale %.3f +- %.3f  stretch %.3f +- %.3f  shift %.1f min" % (r.x[0], np.sqrt(cov[0,0]), r.x[1], np.sqrt(cov[1,1]), r.x[2]*1440), "rms", sig)
    for st in (0.9, 1.0, 1.1, 1.2, 1.4):
        rr = least_squares(lambda q: (1 - q[0] * (1 - tmpl(dt - q[1], st))) - fl, [1.0, 0.0])
        print("  stretch", st, "chi2", round(float(np.sum(rr.fun**2) / sig**2), 1))
