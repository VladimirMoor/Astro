"""KOI-1884.01: is the transit on the faint Gaia DR4 neighbour (~0.9")?

    .venv/bin/python results/nbody/koi1884/neighbour_check.py

Inputs (fetched live, saved next to this script):
- Gaia DR4 gaia_source for the target 2076325042161891712 and its nss_multiplicity partner 2076325046465661056
  (ESA TAP);
- Kepler DR25 KOI table difference-image centroid offsets from the KIC position (koi_dikco_*) and from the
  out-of-transit centroid (koi_dicco_*) (NASA Exoplanet Archive TAP).
The difference image shows only the source that dims, so its centroid sits on the transiting star. We predict
that offset (relative to the KIC position, which is what koi_dikco_* is measured from) for the target and for the
neighbour, at the mean Kepler epoch 2011.5, and compare. A 0.1" systematic floor is added to the DR25 errors
(Bryson et al. 2013 recommend treating offsets below ~0.1" with caution).
Output: neighbour_check.json.
"""

import io
import json
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy.stats import chi2 as chi2_dist

HERE = Path(__file__).resolve().parent
TARGET, NEIGHBOUR, KIC = 2076325042161891712, 2076325046465661056, 4851530
EPOCH_KEPLER, EPOCH_KIC = 2011.5, 2000.0
FLOOR = 0.1


def tap(url, query, **kw):
    r = requests.post(url, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query, **kw},
                      timeout=120)
    r.raise_for_status()
    return pd.read_csv(io.StringIO(r.text))


gaia = tap("https://gea.esac.esa.int/tap-server/tap/sync",
           f"SELECT source_id, ra, dec, phot_g_mean_mag, parallax, parallax_error, pmra, pmdec, astrometry_origin, "
           f"ipd_frac_multi_peak FROM gaiadr4.gaia_source WHERE source_id IN ({TARGET}, {NEIGHBOUR})")
r = requests.get("https://exoplanetarchive.ipac.caltech.edu/TAP/sync", timeout=120, params={
    "query": "select kepoi_name, koi_disposition, koi_score, koi_fpflag_nt, koi_fpflag_co, koi_comment, ra, dec, "
             "koi_dicco_mra, koi_dicco_mra_err, koi_dicco_mdec, koi_dicco_mdec_err, koi_dikco_mra, koi_dikco_mra_err, "
             f"koi_dikco_mdec, koi_dikco_mdec_err from q1_q17_dr25_koi where kepid={KIC}", "format": "csv"})
koi = pd.read_csv(io.StringIO(r.text))
gaia.to_csv(HERE / "neighbour_gaia_dr4.csv", index=False)
koi.to_csv(HERE / "neighbour_dr25_centroids.csv", index=False)

g = gaia.set_index("source_id")
t, n = g.loc[TARGET], g.loc[NEIGHBOUR]
cosd = np.cos(np.radians(t.dec))


def pos(row, epoch):
    """(east, north) in arcsec of a Gaia source at `epoch`, relative to the target at J2017.5."""
    dt = epoch - 2017.5
    return np.array([(row.ra - t.ra) * cosd * 3600 + row.pmra * dt / 1000,
                     (row.dec - t.dec) * 3600 + row.pmdec * dt / 1000])


kic_row = koi.iloc[0]
kic = np.array([(kic_row.ra - t.ra) * cosd * 3600, (kic_row.dec - t.dec) * 3600])   # KIC position, J2000 coords
out = {"gaia": {"target_G": float(t.phot_g_mean_mag), "neighbour_G": float(n.phot_g_mean_mag),
                "delta_G": float(n.phot_g_mean_mag - t.phot_g_mean_mag),
                "flux_ratio": float(10 ** (-0.4 * (n.phot_g_mean_mag - t.phot_g_mean_mag))),
                "parallax_target": float(t.parallax), "parallax_neighbour": float(n.parallax),
                "parallax_err_neighbour": float(n.parallax_error),
                "pm_target": [float(t.pmra), float(t.pmdec)], "pm_neighbour": [float(n.pmra), float(n.pmdec)],
                "relative_pm_masyr": float(np.hypot(n.pmra - t.pmra, n.pmdec - t.pmdec)),
                "neighbour_offset_2017_5": pos(n, 2017.5).round(3).tolist(),
                "neighbour_offset_2011_5": pos(n, EPOCH_KEPLER).round(3).tolist(),
                "separation_2011_5": float(np.hypot(*pos(n, EPOCH_KEPLER)))},
       "kic_minus_target_2017_5": kic.round(3).tolist(), "planets": {}}
for _, k in koi.iterrows():
    obs = np.array([k.koi_dikco_mra, k.koi_dikco_mdec])
    err = np.hypot([k.koi_dikco_mra_err, k.koi_dikco_mdec_err], FLOOR)
    res = {}
    for name, row in (("target", t), ("neighbour", n)):
        pred = pos(row, EPOCH_KEPLER) - kic
        c2 = float(np.sum(((obs - pred) / err) ** 2))
        res[name] = {"predicted_offset_from_kic": pred.round(3).tolist(), "chi2": round(c2, 2),
                     "p": float(chi2_dist.sf(c2, 2))}
    out["planets"][k.kepoi_name] = {"disposition_dr25": k.koi_disposition, "score": float(k.koi_score),
                                    "fpflag_nt": int(k.koi_fpflag_nt), "fpflag_co": int(k.koi_fpflag_co),
                                    "comment": k.koi_comment,
                                    "observed_offset_from_kic": obs.tolist(), "error_with_floor": err.round(3).tolist(),
                                    **res}
(HERE / "neighbour_check.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
