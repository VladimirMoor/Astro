"""Gaia DR4 accelerations of Kepler planet hosts: own fits of the DR4 epoch astrometry.

    .venv/bin/python scripts/gaia_accel_hosts.py fetch [csv]     # epoch astrometry via the ESA DataLink (cached)
    .venv/bin/python scripts/gaia_accel_hosts.py fit [names...]  # single / accel / jerk / Keplerian grid per host

Data model (Gaia DR4 epoch astrometry, one row per field-of-view transit, ten CCD measurements in it):
centroid_pos_al = w (mas), the along-scan position on the tangent plane at (ra0, dec0);
dw/d(ra*) = sin(scan_pos_angle), dw/d(dec) = cos(scan_pos_angle), dw/d(parallax) = parallax_factor_al,
dw/d(nu_eff) = colour_factor_al; t = barycentric TCB years from J2017.5. Only CCDs with used_by_agis_al.
(Following the description in the public Skydex finding gaia-dr4-2080412755816404224, own implementation.)

The ten CCDs of a transit share the attitude error, so they are averaged into one along-scan point per transit
(weighted mean, mean time); an error floor per transit is then set so that the best model has reduced chi2 = 1.

Models (all linear for fixed non-linear parameters):
  base (6): d_ra, d_dec, parallax, pmra, pmdec, d_nu_eff
  accel (+2): 0.5 t^2 (a_ra sin th + a_dec cos th); jerk (+4): ... + t^3/6 (j_ra sin th + j_dec cos th)
  orbit (+4): photocentre Kepler orbit with Thiele-Innes A, B, F, G for each (P, e, T_peri) on a grid:
      d_ra* = B X + G Y, d_dec = A X + F Y, X = cos E - e, Y = sqrt(1 - e^2) sin E.
From A, B, F, G: a0 (photocentre semi-major axis); with the parallax and M1, the dark-companion mass M2 solves
a0/plx = a_rel M2/(M1 + M2), a_rel^3 = (M1 + M2) P^2 (au, yr, Msun). A luminous companion needs a larger M2.
Output per host: chi2 of each model, the profile chi2_min(P), and the M2 range of grid points within
Delta chi2 < 4 of the global minimum at each P (results/gaia_dr4/accel_hosts/epoch_fits.json).
"""
import csv
import io
import json
import math
import os
import sys
import time
import urllib.request
import zipfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results" / "gaia_dr4" / "accel_hosts"
CACHE = ROOT / "data" / "gaia_epoch"
URL = ("https://gea.esac.esa.int/data-server/data?ID={ids}&RETRIEVAL_TYPE=EPOCH_ASTROMETRY"
       "&DATA_STRUCTURE=DATAMODEL_STANDARD&RELEASE=Gaia+DR4&FORMAT=csv")
YEAR_NS = 365.25 * 86400e9
REF = 2017.5


def fname(sid):
    return CACHE / f"EPOCH_ASTROMETRY_Gaia_DR4_{sid}.csv"


def fetch(ids, batch=10):
    CACHE.mkdir(parents=True, exist_ok=True)
    todo = [str(i) for i in ids if not fname(i).exists()]
    print(len(ids), "wanted,", len(todo), "to fetch", flush=True)
    for k in range(0, len(todo), batch):
        chunk = todo[k:k + batch]
        url = URL.format(ids=",".join(f"Gaia+DR4+{i}" for i in chunk))
        for attempt in range(3):
            try:
                body = urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "python-research"}),
                                              timeout=1200).read()
                if body[:2] == b"PK":
                    z = zipfile.ZipFile(io.BytesIO(body))
                    for n in z.namelist():
                        (CACHE / os.path.basename(n)).write_bytes(z.read(n))
                elif body.lstrip()[:11] == b"solution_id" and len(chunk) == 1:
                    fname(chunk[0]).write_bytes(body)
                else:
                    raise RuntimeError(repr(body[:200]))
                break
            except Exception as e:
                print("  retry", attempt + 1, repr(e)[:120], flush=True)
                time.sleep(30)
        print(f"  {k + len(chunk)}/{len(todo)}", flush=True)


def _arr(s, kind=float):
    s = s.strip().strip('"').strip("()")
    if kind is bool:
        return np.array([x.strip().lower() == "true" for x in s.split(",")])
    return np.array([float("nan") if x.strip().lower() in ("nan", "null", "") else float(x) for x in s.split(",")])


def load(sid):
    """Transit-averaged along-scan points."""
    T = []
    for r in csv.DictReader(open(fname(sid))):
        tcb = _arr(r["obs_time_tcb"])
        pos, err = _arr(r["centroid_pos_al"]), _arr(r["centroid_pos_error_al"])
        used = _arr(r["used_by_agis_al"], bool)
        th = np.radians(_arr(r["scan_pos_angle"]))
        col = np.nan_to_num(_arr(r["colour_factor_al"]))
        exn = float(r["agis_source_excess_noise"] or 0.0)
        ok = used & np.isfinite(pos) & np.isfinite(err) & np.isfinite(tcb) & (err > 0) & (np.abs(pos) < 1e5)
        if ok.sum() == 0:
            continue
        wgt = 1 / err[ok] ** 2
        t = (tcb[ok] + float(r["obs_time_bary_corr"])) / YEAR_NS + 2010.0 - REF
        T.append([np.average(t, weights=wgt), np.average(np.sin(th[ok]), weights=wgt),
                  np.average(np.cos(th[ok]), weights=wgt), float(r["parallax_factor_al"]),
                  np.average(col[ok], weights=wgt), np.average(pos[ok], weights=wgt),
                  math.sqrt(1 / wgt.sum() + exn ** 2), int(ok.sum())])
    a = np.array(T)
    keys = ["t", "sin", "cos", "pf", "cf", "w", "sig", "nccd"]
    return {k: a[:, i] for i, k in enumerate(keys)}


def base_cols(d, extra=()):
    t, s, c = d["t"], d["sin"], d["cos"]
    cols = [s, c, d["pf"], t * s, t * c, d["cf"]]
    if "accel" in extra or "jerk" in extra:
        cols += [0.5 * t * t * s, 0.5 * t * t * c]
    if "jerk" in extra:
        cols += [t ** 3 / 6 * s, t ** 3 / 6 * c]
    return np.column_stack(cols)


def wls(A, y, sig):
    Aw, yw = A / sig[:, None], y / sig
    p, *_ = np.linalg.lstsq(Aw, yw, rcond=None)
    r = yw - Aw @ p
    return p, float(r @ r)


def kepler_xy(t, P, e, tp):
    M = 2 * np.pi * (t - tp) / P
    E = M.copy()
    for _ in range(40):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)


def a0_from_ti(A, B, F, G):
    u = (A * A + B * B + F * F + G * G) / 2
    v = A * G - B * F
    return math.sqrt(u + math.sqrt(max(u * u - v * v, 0)))


def m2_dark(a0_mas, plx, m1, P):
    ap = a0_mas / plx                                # au
    lo, hi = 1e-5, 50.0
    for _ in range(80):
        m2 = math.sqrt(lo * hi)
        a = ((m1 + m2) * P * P) ** (1 / 3)
        if a * m2 / (m1 + m2) > ap:
            hi = m2
        else:
            lo = m2
    return m2


PERIODS = np.exp(np.linspace(np.log(0.3), np.log(80.0), 70))
ECCS = [0.0, 0.25, 0.5, 0.75]
NPH = 16


def fit_host(sid, m1, cat=None):
    d = load(sid)
    y = d["w"]
    res = {"n_transits": int(len(y)), "n_ccd": int(d["nccd"].sum()), "t_span_yr": float(np.ptp(d["t"]))}
    sig0 = d["sig"]
    models = {}
    for name, extra in (("single", ()), ("accel", ("accel",)), ("jerk", ("jerk",))):
        A = base_cols(d, extra)
        models[name] = (A, *wls(A, y, sig0))
    # orbit grid
    grid = []
    A0 = base_cols(d)
    for P in PERIODS:
        for e in ECCS:
            for k in range(NPH if e > 0 else NPH // 2):
                tp = (k / (NPH if e > 0 else NPH // 2)) * P
                X, Y = kepler_xy(d["t"], P, e, tp)
                A = np.column_stack([A0, X * d["cos"], Y * d["cos"], X * d["sin"], Y * d["sin"]])  # A, F, B, G
                p, c2 = wls(A, y, sig0)
                grid.append((P, e, tp, c2, p[6], p[7], p[8], p[9], p[2]))
    g = np.array(grid)
    best_chi = min(g[:, 3].min(), models["jerk"][2])
    # error floor: per-transit floor so that the best model has reduced chi2 = 1
    nbest = len(y) - 10
    floor = 0.0
    if best_chi / nbest > 1:
        lo, hi = 0.0, 5.0
        ibest = int(np.argmin(g[:, 3]))
        P, e, tp = g[ibest, :3]
        X, Y = kepler_xy(d["t"], P, e, tp)
        Ab = np.column_stack([A0, X * d["cos"], Y * d["cos"], X * d["sin"], Y * d["sin"]])
        for _ in range(50):
            fl = (lo + hi) / 2
            _, c2 = wls(Ab, y, np.hypot(sig0, fl))
            lo, hi = (fl, hi) if c2 / nbest > 1 else (lo, fl)
        floor = (lo + hi) / 2
    sig = np.hypot(sig0, floor)
    res["error_floor_mas"] = floor
    res["median_sigma_mas"] = float(np.median(sig))
    chis = {}
    for name, (A, _, _) in models.items():
        p, c2 = wls(A, y, sig)
        chis[name] = c2
        if name == "accel":
            res["accel_masyr2"] = [float(p[6]), float(p[7])]
        if name == "jerk":
            res["jerk_fit"] = dict(a=[float(p[6]), float(p[7])], j=[float(p[8]), float(p[9])])
    res["chi2"] = chis
    res["dchi2_accel_vs_single"] = chis["single"] - chis["accel"]
    res["dchi2_jerk_vs_accel"] = chis["accel"] - chis["jerk"]
    # recompute grid chi2 with the floor
    G2 = []
    for P in PERIODS:
        for e in ECCS:
            for k in range(NPH if e > 0 else NPH // 2):
                tp = (k / (NPH if e > 0 else NPH // 2)) * P
                X, Y = kepler_xy(d["t"], P, e, tp)
                A = np.column_stack([A0, X * d["cos"], Y * d["cos"], X * d["sin"], Y * d["sin"]])
                p, c2 = wls(A, y, sig)
                a0 = a0_from_ti(p[6], p[8], p[7], p[9])
                G2.append((P, e, c2, a0, p[2]))
    G2 = np.array(G2)
    cmin = G2[:, 2].min()
    res["dchi2_orbit_vs_single"] = chis["single"] - cmin
    res["dchi2_orbit_vs_jerk"] = chis["jerk"] - cmin
    prof = []
    plx = float(np.median(G2[:, 4]))
    res["parallax_fit"] = plx
    for P in PERIODS:
        m = G2[:, 0] == P
        sub = G2[m]
        ok = sub[:, 2] < cmin + 4
        row = {"P_yr": float(P), "dchi2": float(sub[:, 2].min() - cmin)}
        if ok.any():
            ms = [m2_dark(a0, plx, m1, P) for a0 in sub[ok, 3]]
            row.update(m2_min=float(min(ms)), m2_max=float(max(ms)), a0_min=float(sub[ok, 3].min()))
        prof.append(row)
    res["profile"] = prof
    allowed = [r for r in prof if "m2_min" in r]
    if allowed:
        res["allowed_P_yr"] = [allowed[0]["P_yr"], allowed[-1]["P_yr"]]
        res["m2_min_overall_msun"] = min(r["m2_min"] for r in allowed)
        ib = int(np.argmin([r["dchi2"] for r in prof]))
        res["best_P_yr"] = prof[ib]["P_yr"]
    if cat is not None:
        res["catalogue_accel_masyr2"] = cat
    return res


def main():
    if sys.argv[1] == "fetch":
        import pandas as pd
        src = sys.argv[2] if len(sys.argv) > 2 else OUT / "planet_hosts_accel.csv"
        fetch(list(pd.read_csv(src).source_id))
        return
    import pandas as pd
    m = pd.read_csv(OUT / "planet_hosts_accel.csv")
    want = sys.argv[2:]
    out_path = OUT / "epoch_fits.json"
    allres = json.loads(out_path.read_text()) if out_path.exists() else {}
    for r in m.itertuples():
        label = (r.names if isinstance(r.names, str) else r.kois)
        if want and not any(w in str(label) or w in str(r.kois) for w in want):
            continue
        if not fname(r.source_id).exists():
            print("no epoch data", label)
            continue
        m1 = r.mass_flame if np.isfinite(r.mass_flame) else 1.0
        t0 = time.time()
        res = fit_host(r.source_id, m1, cat=[r.acceleration_ra, r.acceleration_dec])
        res.update(label=label, kois=r.kois, source_id=int(r.source_id), m1=m1, dist_pc=float(r.dist_pc))
        allres[str(r.source_id)] = res
        out_path.write_text(json.dumps(allres, indent=1))
        print(f"{label[:45]:45s} n={res['n_transits']:3d} floor={res['error_floor_mas']:.3f} "
              f"acc={np.round(res['accel_masyr2'], 3)} cat={np.round(res['catalogue_accel_masyr2'], 3)} "
              f"dchi2 acc {res['dchi2_accel_vs_single']:.0f} jerk {res['dchi2_jerk_vs_accel']:.0f} "
              f"orbit-jerk {res['dchi2_orbit_vs_jerk']:.0f}; P {res.get('allowed_P_yr')} "
              f"best {res.get('best_P_yr', float('nan')):.1f} yr; M2min {res.get('m2_min_overall_msun', float('nan')) * 1047.6:.1f} MJ "
              f"({time.time() - t0:.0f}s)", flush=True)


if __name__ == "__main__":
    main()
