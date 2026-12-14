"""Меняется ли покраснение звёзд за облаком за 5,5 года Gaia DR4? Зонд структуры межзвёздной пыли на масштабах ~10-50 а.е.

Звезда и облако движутся друг относительно друга, луч зрения за 5,5 года смещается в облаке на
Δx = Δμ · d_облака · T (Тельца: ~20 мсд/год × 140 пк × 5,5 года ≈ 15 а.е.). Если пыль неоднородна на
таких масштабах, E(BP-RP) звезды медленно меняется, а блеск в G меняется вместе с ним как A_G ≈ 2·E(BP-RP).

Данные: массовое хранилище Gaia DR4 (CDN): GaiaSource и EpochPhotometry одного региона HEALPix.
Для каждой звезды: линейный тренд цвета BP-RP и блеска G по прохождениям. Сравнение разброса
трендов у звёзд с большим E(BP-RP) и у контрольных (малый E) того же G и наблюдаемого цвета.

Запуск (нужен pyarrow): <python с pyarrow> scripts/ism_colour_trends.py fetch REGION_RA REGION_DEC NAME
                       <python> scripts/ism_colour_trends.py analyse NAME
"""
import json
import pathlib
import sys
import time

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from gaia_bulk import files_for  # noqa: E402

OUT = ROOT / "results" / "ism_trends"
CACHE = ROOT / "data" / "ism_trends"
SRC_COLS = ["source_id", "ra", "dec", "parallax", "parallax_over_error", "pmra", "pmdec", "phot_g_mean_mag", "bp_rp",
            "ruwe", "ebpminrp", "distance_gspphot", "teff", "logg", "phot_variable_flag", "phot_bp_n_obs",
            "phot_rp_n_obs", "ipd_frac_multi_peak"]
EP_COLS = ["source_id", "g_obs_time", "g_mag", "g_flux_over_error", "bp_mag", "bp_flux_over_error", "rp_mag",
           "rp_flux_over_error", "transit_proc_flags"]
G_RANGE = (11.0, 17.0)
T_REF = 2017.5  # годы; obs_time в DR4 — сутки TCB от J2010.0


def s3():
    from pyarrow import fs
    return fs.S3FileSystem(anonymous=True, endpoint_override="https://gaia-dr4.eu-1.cdn77-storage.com", region="eu-1",
                            connect_timeout=30, request_timeout=180)


def read_retry(fsys, path, columns, tries=6):
    """Чтение parquet с CDN с повторами: хранилище иногда обрывает соединение по таймауту."""
    import pyarrow.parquet as pq
    for k in range(tries):
        try:
            return pq.read_table(fsys.open_input_file(path), columns=columns)
        except OSError as e:
            if k == tries - 1:
                raise
            print(f"  retry {k + 1} {path.rsplit('/', 1)[-1]}: {str(e)[:80]}", flush=True)
            time.sleep(20 * (k + 1))


def fetch(ra, dec, name):
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq
    CACHE.mkdir(parents=True, exist_ok=True)
    fsys = s3()
    reg, files = files_for("GaiaSource", ra, dec)
    src = pa.concat_tables([read_retry(fsys, p, SRC_COLS) for p, _ in files])
    g = src["phot_g_mean_mag"]
    m = pc.and_(pc.and_(pc.greater_equal(g, G_RANGE[0]), pc.less(g, G_RANGE[1])),
                pc.and_(pc.less(src["ruwe"], 1.4), pc.is_valid(src["ebpminrp"])))
    m = pc.and_(m, pc.and_(pc.greater(src["phot_bp_n_obs"], 30), pc.greater(src["phot_rp_n_obs"], 30)))
    src = src.filter(pc.fill_null(m, False))
    print(f"region {reg}: {src.num_rows} stars G {G_RANGE}, ruwe<1.4, with E(BP-RP)", flush=True)
    np.savez(CACHE / f"{name}_src.npz", **{c: src[c].to_numpy(zero_copy_only=False) for c in SRC_COLS})
    keep = pa.array(src["source_id"].to_numpy())
    reg_e, efiles = files_for("Photometry/EpochPhotometry", ra, dec)
    assert reg_e == reg, (reg, reg_e)
    parts = []
    for i, (p, size) in enumerate(efiles):
        t0 = time.time()
        t = read_retry(fsys, p, EP_COLS)
        t = t.filter(pc.is_in(t["source_id"], value_set=keep))
        parts.append({c: t[c].to_numpy(zero_copy_only=False) for c in EP_COLS})
        print(f"  {i + 1}/{len(efiles)} {size / 1e6:.0f} MB -> {t.num_rows} rows, {time.time() - t0:.0f} s", flush=True)
    ep = {c: np.concatenate([q[c] for q in parts]) for c in EP_COLS}
    np.savez(CACHE / f"{name}_epoch.npz", **ep)


def trends(name):
    """Линейные тренды цвета и блеска для каждой звезды."""
    ep = dict(np.load(CACHE / f"{name}_epoch.npz"))
    o = np.argsort(ep["source_id"], kind="stable")
    ep = {k: v[o] for k, v in ep.items()}
    sid = ep["source_id"]
    t = ep["g_obs_time"] / 365.25 + 2010.0 - T_REF
    c = ep["bp_mag"] - ep["rp_mag"]
    sc = 1.0857 * np.hypot(1 / ep["bp_flux_over_error"], 1 / ep["rp_flux_over_error"])
    g = ep["g_mag"]
    sg = 1.0857 / ep["g_flux_over_error"]
    ok = np.isfinite(t) & np.isfinite(c) & np.isfinite(g) & (sc > 0) & (sg > 0)
    cut = np.flatnonzero(np.diff(sid)) + 1
    starts = np.r_[0, cut]
    ends = np.r_[cut, len(sid)]
    rows = []
    for a, b in zip(starts, ends):
        k = ok[a:b]
        if k.sum() < 25:
            continue
        tt, cc, ss, gg, sgg = t[a:b][k], c[a:b][k], sc[a:b][k], g[a:b][k], sg[a:b][k]
        res = []
        for y, s in ((cc, ss), (gg, sgg)):
            keep = np.ones(len(y), bool)
            for _ in range(3):  # отбрасываем выбросы > 5 MAD
                A = np.c_[np.ones(keep.sum()), tt[keep]]
                coef = np.linalg.lstsq(A, y[keep], rcond=None)[0]
                r = y - (coef[0] + coef[1] * tt)
                mad = 1.4826 * np.median(np.abs(r[keep] - np.median(r[keep])))
                keep = np.abs(r) < 5 * max(mad, 1e-4)
            n = keep.sum()
            if n < 20 or np.ptp(tt[keep]) < 2.0:
                res = None
                break
            A = np.c_[np.ones(n), tt[keep]]
            coef, *_ = np.linalg.lstsq(A, y[keep], rcond=None)
            r = y[keep] - A @ coef
            sig = 1.4826 * np.median(np.abs(r - np.median(r)))  # эмпирический разброс точки
            cov = np.linalg.inv(A.T @ A) * sig ** 2
            # квадратичный член: изгиб (событие внутри интервала)
            A2 = np.c_[A, tt[keep] ** 2 - np.mean(tt[keep] ** 2)]
            c2 = np.linalg.lstsq(A2, y[keep], rcond=None)[0]
            cov2 = np.linalg.inv(A2.T @ A2) * sig ** 2
            res += [coef[1], np.sqrt(cov[1, 1]), c2[2], np.sqrt(cov2[2, 2]), sig, n, np.median(s[keep])]
        if res is None:
            continue
        rows.append([sid[a], np.ptp(tt)] + res)
    cols = ["source_id", "span_yr",
            "c_slope", "c_slope_err", "c_quad", "c_quad_err", "c_scatter", "c_n", "c_err_med",
            "g_slope", "g_slope_err", "g_quad", "g_quad_err", "g_scatter", "g_n", "g_err_med"]
    arr = np.array(rows, dtype=float)
    out = {k: arr[:, i] for i, k in enumerate(cols)}
    out["source_id"] = np.array([r[0] for r in rows], dtype=np.int64)
    np.savez(CACHE / f"{name}_trends.npz", **out)
    return out



def robust_sd(x):
    x = x[np.isfinite(x)]
    return 1.4826 * np.median(np.abs(x - np.median(x))) if len(x) > 5 else np.nan


def analyse(name, cloud_pm=(7.0, -21.0), d_cloud=140.0, e_hi=0.5, e_lo=0.15, d_min=250.0):
    src = dict(np.load(CACHE / f"{name}_src.npz", allow_pickle=True))
    tr = dict(np.load(CACHE / f"{name}_trends.npz"))
    i = np.searchsorted(src["source_id"], tr["source_id"])
    o = np.argsort(src["source_id"])
    src = {k: v[o] for k, v in src.items()}
    i = np.searchsorted(src["source_id"], tr["source_id"])
    assert np.all(src["source_id"][i] == tr["source_id"])
    s = {k: v[i] for k, v in src.items()}
    var = np.array([str(v) for v in s["phot_variable_flag"]])
    E, G, BR = s["ebpminrp"], s["phot_g_mean_mag"], s["bp_rp"]
    dist = np.where(s["parallax_over_error"] > 5, 1000 / np.maximum(s["parallax"], 1e-3), s["distance_gspphot"])
    dmu = np.hypot(s["pmra"] - cloud_pm[0], s["pmdec"] - cloud_pm[1])
    dx_au = dmu * 1e-3 * d_cloud * np.median(tr["span_yr"])  # смещение луча в облаке, а.е.
    base = (s["ipd_frac_multi_peak"] < 5) & (var != "VARIABLE") & np.isfinite(tr["c_slope"])
    hi = base & (E > e_hi) & (dist > d_min)
    lo = base & (E < e_lo)
    rep = {"name": name, "n_trend": int(len(E)), "n_hi": int(hi.sum()), "n_lo": int(lo.sum()),
           "median_dx_au_hi": float(np.median(dx_au[hi])), "median_E_hi": float(np.median(E[hi])), "bins": []}
    # контроль: тот же G и наблюдаемый цвет
    for g0 in np.arange(11, 17, 1.0):
        for b0 in np.arange(0.5, 3.5, 0.5):
            sel = lambda m: m & (G >= g0) & (G < g0 + 1) & (BR >= b0) & (BR < b0 + 0.5)  # noqa: E731
            h, l_ = sel(hi), sel(lo)
            if h.sum() < 30 or l_.sum() < 30:
                continue
            row = {"G": g0, "bp_rp": b0, "n_hi": int(h.sum()), "n_lo": int(l_.sum()),
                   "E_hi": float(np.median(E[h])), "E_lo": float(np.median(E[l_]))}
            for q in ("c_slope", "g_slope", "c_quad"):
                row[q + "_sd_hi"] = float(robust_sd(tr[q][h]))
                row[q + "_sd_lo"] = float(robust_sd(tr[q][l_]))
                row[q + "_err_hi"] = float(np.median(tr[q + "_err"][h]))
                row[q + "_err_lo"] = float(np.median(tr[q + "_err"][l_]))
                zh, zl = tr[q][h] / tr[q + "_err"][h], tr[q][l_] / tr[q + "_err"][l_]
                row[q + "_frac5_hi"] = float(np.mean(np.abs(zh) > 5))
                row[q + "_frac5_lo"] = float(np.mean(np.abs(zl) > 5))
            rep["bins"].append(row)
    # кандидаты: значимый тренд цвета у покрасневших, с наклоном G/цвет как у пыли
    z = tr["c_slope"] / tr["c_slope_err"]
    ratio = tr["g_slope"] / tr["c_slope"]
    cand = hi & (np.abs(z) > 6)
    idx = np.flatnonzero(cand)
    rep["candidates"] = [{
        "source_id": int(s["source_id"][j]), "ra": float(s["ra"][j]), "dec": float(s["dec"][j]),
        "G": float(G[j]), "bp_rp": float(BR[j]), "E": float(E[j]), "dist_pc": float(dist[j]),
        "teff": float(s["teff"][j]), "logg": float(s["logg"][j]), "dx_au": float(dx_au[j]),
        "c_slope_mmag_yr": 1e3 * float(tr["c_slope"][j]), "c_z": float(z[j]),
        "g_slope_mmag_yr": 1e3 * float(tr["g_slope"][j]), "dG_dc": float(ratio[j]),
        "c_quad_z": float(tr["c_quad"][j] / tr["c_quad_err"][j])} for j in idx]
    rep["n_cand"] = len(idx)
    rep["n_cand_dustlike"] = int(np.sum((ratio[idx] > 1.2) & (ratio[idx] < 3.0)))
    # то же у контрольных, для сравнения частоты
    zl = lo & (np.abs(z) > 6)
    rep["n_ctrl_sig"] = int(zl.sum())
    rep["n_ctrl_sig_dustlike"] = int(np.sum(zl & (ratio > 1.2) & (ratio < 3.0)))
    OUT.mkdir(parents=True, exist_ok=True)
    json.dump(rep, open(OUT / f"{name}_analysis.json", "w"), indent=1)
    return rep


E_BINS = [0.0, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5, 9.0]


def by_extinction(name, d_min=250.0, cloud_pm=(7.0, -21.0), d_cloud=140.0):
    """Разброс трендов цвета в зависимости от E(BP-RP).

    Нормировка: z = наклон / ошибка, затем делим на робастный разброс z в ячейке G (0,5) × наблюдаемый BP-RP (0,25)
    по всем звёздам (калибровка ошибок). Если пыль меняется на ~15 а.е., разброс и хвосты растут с E.
    """
    src = dict(np.load(CACHE / f"{name}_src.npz", allow_pickle=True))
    tr = dict(np.load(CACHE / f"{name}_trends.npz"))
    o = np.argsort(src["source_id"])
    src = {k: v[o] for k, v in src.items()}
    i = np.searchsorted(src["source_id"], tr["source_id"])
    s = {k: v[i] for k, v in src.items()}
    var = np.array([str(v) for v in s["phot_variable_flag"]])
    E, G, BR = s["ebpminrp"], s["phot_g_mean_mag"], s["bp_rp"]
    dist = np.where(s["parallax_over_error"] > 5, 1000 / np.maximum(s["parallax"], 1e-3), s["distance_gspphot"])
    T = np.median(tr["span_yr"])
    dx = np.hypot(s["pmra"] - cloud_pm[0], s["pmdec"] - cloud_pm[1]) * 1e-3 * d_cloud * T
    good = (s["ipd_frac_multi_peak"] < 5) & (var != "VARIABLE") & np.isfinite(tr["c_slope"]) & (dist > d_min)
    zc = tr["c_slope"] / tr["c_slope_err"]
    zg = tr["g_slope"] / tr["g_slope_err"]
    zq = tr["c_quad"] / tr["c_quad_err"]
    cell = (np.floor((G - 11) / 0.5) * 100 + np.floor(np.clip(BR, -1, 5) / 0.25)).astype(int)
    norm = {}
    for z, key in ((zc, "c"), (zg, "g"), (zq, "q")):
        zn = np.full_like(z, np.nan)
        for c in np.unique(cell[good]):
            m = good & (cell == c)
            if m.sum() >= 20:
                zn[m] = z[m] / robust_sd(z[m])
        norm[key] = zn
    rows = []
    for e0, e1 in zip(E_BINS[:-1], E_BINS[1:]):
        m = good & (E >= e0) & (E < e1) & np.isfinite(norm["c"])
        if m.sum() < 20:
            continue
        sl = 1e3 * tr["c_slope"][m]
        err = 1e3 * tr["c_slope_err"][m]
        rows.append({
            "E_range": [e0, e1], "n": int(m.sum()), "E_med": float(np.median(E[m])), "G_med": float(np.median(G[m])),
            "dx_au_med": float(np.median(dx[m])),
            "zc_sd": float(robust_sd(norm["c"][m])), "zg_sd": float(robust_sd(norm["g"][m])),
            "zq_sd": float(robust_sd(norm["q"][m])),
            "frac_zc_gt4": float(np.mean(np.abs(norm["c"][m]) > 4)), "frac_zc_gt6": float(np.mean(np.abs(norm["c"][m]) > 6)),
            "frac_zq_gt4": float(np.mean(np.abs(norm["q"][m]) > 4)),
            "slope_sd_mmag_yr": float(robust_sd(sl)), "slope_err_med_mmag_yr": float(np.median(err)),
        })
    # ограничение: избыточный разброс изменения цвета за T, в долях E
    ref = rows[0]
    for r in rows:
        ex2 = max(r["zc_sd"] ** 2 - ref["zc_sd"] ** 2, 0.0)
        r["excess_sd_mmag_over_T"] = float(np.sqrt(ex2) * r["slope_err_med_mmag_yr"] * T)
        # 2-сигма верхний предел на избыток: разброс sd оценивается с ошибкой ~ sd/sqrt(2n)
        lim = np.sqrt(max((r["zc_sd"] + 2 * r["zc_sd"] / np.sqrt(2 * r["n"])) ** 2 - ref["zc_sd"] ** 2, 0.0))
        r["excess_limit2s_mmag_over_T"] = float(lim * r["slope_err_med_mmag_yr"] * T)
        r["excess_limit2s_frac_of_E"] = float(r["excess_limit2s_mmag_over_T"] / 1e3 / r["E_med"])
    # кандидаты: |z| > 6 по цвету (нормированный), с отношением dG/dc
    zc_n = norm["c"]
    cand = good & (np.abs(zc_n) > 6)
    ratio = tr["g_slope"] / tr["c_slope"]
    cands = [{"source_id": int(s["source_id"][j]), "ra": float(s["ra"][j]), "dec": float(s["dec"][j]),
              "G": float(G[j]), "bp_rp": float(BR[j]), "E": float(E[j]), "dist_pc": float(dist[j]),
              "teff": float(s["teff"][j]), "logg": float(s["logg"][j]), "dx_au": float(dx[j]),
              "c_slope_mmag_yr": 1e3 * float(tr["c_slope"][j]), "zc": float(zc_n[j]),
              "g_slope_mmag_yr": 1e3 * float(tr["g_slope"][j]), "dG_dc": float(ratio[j]), "zq": float(norm["q"][j])}
             for j in np.flatnonzero(cand)]
    rep = {"name": name, "T_yr": float(T), "bins": rows, "candidates": sorted(cands, key=lambda c: -abs(c["zc"]))}
    OUT.mkdir(parents=True, exist_ok=True)
    json.dump(rep, open(OUT / f"{name}_by_E.json", "w"), indent=1)
    return rep


def load_joined(name):
    src = dict(np.load(CACHE / f"{name}_src.npz", allow_pickle=True))
    tr = dict(np.load(CACHE / f"{name}_trends.npz"))
    o = np.argsort(src["source_id"])
    src = {k: v[o] for k, v in src.items()}
    s = {k: v[np.searchsorted(src["source_id"], tr["source_id"])] for k, v in src.items()}
    s["var"] = np.array([str(v) for v in s["phot_variable_flag"]])
    s["dist"] = 1000 / np.maximum(s["parallax"], 1e-3)
    return s, tr


def excess_boot(gs, ge, nboot=300, seed=0):
    """Внутренний разброс наклона блеска (ммаг/год) и его бутстреп-ошибка."""
    def ex(a, b):
        return np.sqrt(max(robust_sd(a) ** 2 - np.median(b) ** 2, 0.0))
    rng = np.random.default_rng(seed)
    bs = [ex(gs[i], ge[i]) for i in (rng.integers(0, len(gs), len(gs)) for _ in range(nboot))]
    return ex(gs, ge), float(np.std(bs))


def dx_test(name, cloud_pm, d_cloud, d_min=300.0, poe_min=5.0):
    """Избыток трендов блеска в ячейках (E, расстояние) × терции смещения луча Δx."""
    s, tr = load_joined(name)
    T = np.median(tr["span_yr"])
    gs, ge = 1e3 * tr["g_slope"], 1e3 * tr["g_slope_err"]
    base = ((s["ipd_frac_multi_peak"] < 5) & (s["var"] != "VARIABLE") & np.isfinite(gs)
            & (s["parallax_over_error"] > poe_min) & (s["dist"] > d_min))
    dx = np.hypot(s["pmra"] - cloud_pm[0], s["pmdec"] - cloud_pm[1]) * 1e-3 * d_cloud * T
    E = s["ebpminrp"]
    rows = []
    for e0, e1 in ((0.0, 0.35), (0.35, 0.6), (0.6, 3.0)):
        for d0, d1 in ((d_min, 900.0), (900.0, 1800.0), (1800.0, 8000.0)):
            m0 = base & (E >= e0) & (E < e1) & (s["dist"] >= d0) & (s["dist"] < d1)
            if m0.sum() < 150:
                continue
            q = np.percentile(dx[m0], [0, 33.3, 66.7, 100])
            for k, (a, b) in enumerate(zip(q[:-1], q[1:])):
                m = m0 & (dx >= a) & (dx <= b)
                ex, err = excess_boot(gs[m], ge[m])
                rows.append({"E": [e0, e1], "d": [d0, d1], "tercile": k, "n": int(m.sum()), "dx_au": float(np.median(dx[m])),
                             "E_med": float(np.median(E[m])), "excess": float(ex), "excess_err": err})
    return rows


def env_test(name, d_min=400.0, poe_min=5.0, r_arcmin=6.0):
    """Избыток трендов блеска в зависимости от покраснения облака вокруг (медиана E соседей в радиусе r)
    и от собственного E звезды. Возвращает строки для таблицы и рисунка."""
    from scipy.spatial import cKDTree
    s, tr = load_joined(name)
    gs, ge = 1e3 * tr["g_slope"], 1e3 * tr["g_slope_err"]
    E = s["ebpminrp"]
    base = ((s["ipd_frac_multi_peak"] < 5) & (s["var"] != "VARIABLE") & np.isfinite(gs)
            & (s["parallax_over_error"] > poe_min) & (s["dist"] > d_min))
    ra, dec = np.radians(s["ra"]), np.radians(s["dec"])
    xyz = np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]
    idx = np.flatnonzero(base)
    nb = cKDTree(xyz[idx]).query_ball_point(xyz[idx], np.radians(r_arcmin / 60))
    Eenv = np.full(len(E), np.nan)
    for k, lst in enumerate(nb):
        lst = [q for q in lst if q != k]
        if len(lst) >= 5:
            Eenv[idx[k]] = np.median(E[idx[lst]])
    ok = base & np.isfinite(Eenv)
    out = {"env": [], "own_vs_env": []}
    for a, b in ((0, 0.3), (0.3, 0.45), (0.45, 0.6), (0.6, 0.8), (0.8, 3)):
        m = ok & (Eenv >= a) & (Eenv < b)
        if m.sum() > 50:
            ex, err = excess_boot(gs[m], ge[m])
            out["env"].append({"Eenv": [a, b], "n": int(m.sum()), "Eenv_med": float(np.median(Eenv[m])),
                               "E_med": float(np.median(E[m])), "excess": float(ex), "excess_err": err})
    eb = ((0, 0.35), (0.35, 0.5), (0.5, 0.7), (0.7, 3))
    for a, b in eb:
        for c, d in eb:
            m = ok & (E >= a) & (E < b) & (Eenv >= c) & (Eenv < d)
            if m.sum() > 60:
                ex, err = excess_boot(gs[m], ge[m])
                out["own_vs_env"].append({"E": [a, b], "Eenv": [c, d], "n": int(m.sum()), "excess": float(ex), "excess_err": err})
    return out

def cloud_pm(name, d_cloud):
    """Собственное движение облака по его молодым звёздам: звёзды на расстоянии облака (±20%), покрасневшие
    или переменные; пик двумерной гистограммы (мсд/год) и медиана в радиусе 3 мсд/год вокруг пика."""
    src = dict(np.load(CACHE / f"{name}_src.npz", allow_pickle=True))
    var = np.array([str(v) for v in src["phot_variable_flag"]])
    plx = src["parallax"]
    m = ((src["parallax_over_error"] > 10) & (plx > 1000 / (1.2 * d_cloud)) & (plx < 1000 / (0.8 * d_cloud))
         & ((src["ebpminrp"] > 0.4) | (var == "VARIABLE")))
    pa, pd = src["pmra"][m], src["pmdec"][m]
    h, xe, ye = np.histogram2d(pa, pd, bins=[np.arange(-40, 40.1, 1.5)] * 2)
    i, j = np.unravel_index(np.argmax(h), h.shape)
    x0, y0 = (xe[i] + xe[i + 1]) / 2, (ye[j] + ye[j + 1]) / 2
    k = np.hypot(pa - x0, pd - y0) < 3
    return {"n_sel": int(m.sum()), "n_peak": int(k.sum()), "pmra": float(np.median(pa[k])), "pmdec": float(np.median(pd[k]))}


def matched_test(name, e_hi=0.5, e_lo=0.3, d_min=400.0, poe_min=5.0, seed=0):
    """Один и тот же тест для всех полей: звёзды с E > e_hi против звёзд того же поля с E < e_lo, подобранных
    по G (±0,1) и наблюдаемому BP-RP (±0,05) без повторов. Отношение избытков трендов блеска."""
    from scipy.spatial import cKDTree
    s, tr = load_joined(name)
    gs, ge = 1e3 * tr["g_slope"], 1e3 * tr["g_slope_err"]
    E = s["ebpminrp"]
    base = ((s["ipd_frac_multi_peak"] < 5) & (s["var"] != "VARIABLE") & np.isfinite(gs)
            & (s["parallax_over_error"] > poe_min) & (s["dist"] > d_min)
            & np.isfinite(s["bp_rp"]) & np.isfinite(s["phot_g_mean_mag"]))
    hi, lo = np.flatnonzero(base & (E > e_hi)), np.flatnonzero(base & (E < e_lo))
    X = np.c_[s["phot_g_mean_mag"] / 0.1, s["bp_rp"] / 0.05]
    tree = cKDTree(X[lo])
    rng = np.random.default_rng(seed)
    used = np.zeros(len(lo), bool)
    a, b = [], []
    for i in rng.permutation(hi):
        d, j = tree.query(X[i], k=8, distance_upper_bound=1.0)
        for dd, jj in zip(np.atleast_1d(d), np.atleast_1d(j)):
            if np.isfinite(dd) and not used[jj]:
                used[jj] = True
                a.append(i)
                b.append(lo[jj])
                break
    a, b = np.array(a), np.array(b)
    if len(a) < 50:
        return {"name": name, "n_pairs": int(len(a))}
    ex_hi, er_hi = excess_boot(gs[a], ge[a])
    ex_lo, er_lo = excess_boot(gs[b], ge[b])
    return {"name": name, "n_hi": int(len(hi)), "n_pairs": int(len(a)), "E_hi": float(np.median(E[a])),
            "E_lo": float(np.median(E[b])), "G": float(np.median(s["phot_g_mean_mag"][a])),
            "excess_hi": ex_hi, "excess_hi_err": er_hi, "excess_lo": ex_lo, "excess_lo_err": er_lo,
            "ratio": ex_hi / ex_lo, "ratio_err": ex_hi / ex_lo * np.hypot(er_hi / ex_hi, er_lo / ex_lo)}


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "fetch":
        fetch(float(sys.argv[2]), float(sys.argv[3]), sys.argv[4])
    elif mode == "trends":
        tr = trends(sys.argv[2])
        print(len(tr["source_id"]), "stars with trends")
    elif mode == "analyse":
        r = analyse(sys.argv[2])
        print({k: v for k, v in r.items() if k not in ("bins", "candidates")})
    elif mode == "byE":
        r = by_extinction(sys.argv[2])
        for b in r["bins"]:
            print(b)
        print(len(r["candidates"]), "candidates")
    elif mode == "env":
        r = env_test(sys.argv[2], **({"d_min": float(sys.argv[3])} if len(sys.argv) > 3 else {}))
        json.dump(r, open(OUT / f"{sys.argv[2]}_env.json", "w"), indent=1)
        for q in r["env"]:
            print(f"Eenv {q['Eenv']} n={q['n']:6d} E={q['E_med']:.2f} excess {q['excess']:.3f} ± {q['excess_err']:.3f}")
        for q in r["own_vs_env"]:
            print(f"  own E {q['E']} env {q['Eenv']} n={q['n']:5d} excess {q['excess']:.3f} ± {q['excess_err']:.3f}")
    elif mode == "dx":
        rows = dx_test(sys.argv[2], (float(sys.argv[3]), float(sys.argv[4])), float(sys.argv[5]),
                       **({"d_min": float(sys.argv[6])} if len(sys.argv) > 6 else {}))
        json.dump(rows, open(OUT / f"{sys.argv[2]}_dx.json", "w"), indent=1)
        for r in rows:
            print(f"E {r['E']} d {r['d']} t{r['tercile']} n={r['n']:5d} dx={r['dx_au']:5.1f} au  E={r['E_med']:.2f}  excess {r['excess']:.3f} ± {r['excess_err']:.3f}")
    elif mode == "cloudpm":
        print(cloud_pm(sys.argv[2], float(sys.argv[3])))
    elif mode == "matched":
        kw = {"e_hi": float(sys.argv[3]), "e_lo": float(sys.argv[4])} if len(sys.argv) > 4 else {}
        r = matched_test(sys.argv[2], **kw)
        json.dump(r, open(OUT / f"{sys.argv[2]}_matched.json", "w"), indent=1)
        print(json.dumps(r))
