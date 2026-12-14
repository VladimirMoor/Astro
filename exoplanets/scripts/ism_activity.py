"""Пыль или активность звёзд (факелы)? Две проверки избыточных трендов за облаками.

По цвету горячие факелы почти неотличимы от пыли (REPORT.md, «Цвет переменности самих звёзд»). Звёзды за облаком
при том же наблюдаемом цвете на самом деле горячее своих пар без пыли, и их активность может быть другой.

1. **Пары по истинным свойствам.** Звезда за облаком (E > 0,5) и звезда без пыли (E < 0,3) того же G (±0,1),
   той же Teff (±100 K) и log g (±0,15) по GSP-Phot; вариант — ещё и то же расстояние (±15%).
   Если избыток — собственная активность горячих звёзд, при таком подборе он должен исчезнуть.
2. **Короткая переменность.** Активные звёзды «дрожат» от прохождения к прохождению (пятна, вращение), пыль —
   нет: за дни луч сдвигается на сотые доли а.е. Берём разброс точек вокруг тренда сверх ошибок и делим пары
   на трети по нему. Активность: вклад в долгие тренды растёт с дрожью. Пыль: не зависит.

Запуск: <python с numpy/scipy> scripts/ism_activity.py
"""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from ism_chroma import FIELDS, MATCH_OBS, combine, pairs, stack  # noqa: E402
from ism_colour_trends import OUT, load_joined, robust_sd  # noqa: E402

MATCH_INTR = (("phot_g_mean_mag", 0.1), ("teff", 100.0), ("logg", 0.15))
MATCH_INTR_D = MATCH_INTR + (("logdist", 0.06),)
MATCH_INTR_J = MATCH_INTR + (("jit", 0.3),)  # + та же короткая «дрожь» (ммаг)
CLOUDS = [n for n in FIELDS if n != "ctrl_hilat"]


def fast_jitter(name, dt_max=1.0):
    """Быстрая «дрожь» блеска G: разности соседних наблюдений с интервалом < dt_max сут.
    Медленные тренды (пыль, циклы) в неё не попадают. Избыток над шумом: sqrt(var(ΔG)/2 − медиана σ²), ммаг.
    Кэш: data/ism_trends/<name>_fastjit.npz."""
    from ism_colour_trends import CACHE
    f = CACHE / f"{name}_fastjit.npz"
    if f.exists():
        z = np.load(f)
        return z["source_id"], z["fjit"], z["npair"]
    ep = np.load(CACHE / f"{name}_epoch.npz")
    sid, t, g, fe = ep["source_id"], ep["g_obs_time"], ep["g_mag"], ep["g_flux_over_error"]
    o = np.lexsort((t, sid))
    sid, t, g, sg = sid[o], t[o], g[o], 1.0857 / fe[o]
    ok = np.isfinite(t) & np.isfinite(g) & np.isfinite(sg)
    same = (sid[1:] == sid[:-1]) & ok[1:] & ok[:-1] & (np.diff(t) < dt_max) & (np.diff(t) > 0)
    d = (g[1:] - g[:-1])[same]
    e2 = (sg[1:] ** 2 + sg[:-1] ** 2)[same] / 2
    who = sid[1:][same]
    # робастно: отсев разностей > 5 MAD внутри звезды не делаем (дорого); берём медианные оценки
    import pandas as pd
    df = pd.DataFrame({"sid": who, "d": d, "e2": e2})
    grp = df.groupby("sid")
    mad = grp["d"].apply(lambda x: (1.4826 * np.median(np.abs(x - np.median(x)))) ** 2 / 2)
    e2m = grp["e2"].median()
    n = grp.size()
    fj = 1e3 * np.sqrt(np.clip(mad.values - e2m.values, 0, None))
    np.savez(f, source_id=mad.index.values, fjit=fj, npair=n.values)
    return mad.index.values, fj, n.values


def mid_jitter(name):
    """«Дрожь» на масштабах дней–месяцев: робастный разброс G вокруг кубического полинома по всем 5,5 годам
    сверх шума, ммаг. Кубика убирает медленные (пылевые) изменения, вращение с пятнами (дни–недели) остаётся.
    Кэш: data/ism_trends/<name>_midjit.npz."""
    from ism_colour_trends import CACHE, T_REF
    f = CACHE / f"{name}_midjit.npz"
    if f.exists():
        z = np.load(f)
        return z["source_id"], z["mjit"]
    ep = np.load(CACHE / f"{name}_epoch.npz")
    o = np.argsort(ep["source_id"], kind="stable")
    sid = ep["source_id"][o]
    t = ep["g_obs_time"][o] / 365.25 + 2010.0 - T_REF
    g = ep["g_mag"][o]
    sg = 1.0857 / ep["g_flux_over_error"][o]
    cut = np.flatnonzero(np.diff(sid)) + 1
    ids, mj = [], []
    for a, b in zip(np.r_[0, cut], np.r_[cut, len(sid)]):
        tt, gg, ss = t[a:b], g[a:b], sg[a:b]
        k = np.isfinite(tt) & np.isfinite(gg) & np.isfinite(ss)
        if k.sum() < 25:
            continue
        tt, gg, ss = tt[k], gg[k], ss[k]
        tt = tt - tt.mean()
        keep = np.ones(len(gg), bool)
        for _ in range(3):
            c = np.polyfit(tt[keep], gg[keep], 3)
            r = gg - np.polyval(c, tt)
            mad = 1.4826 * np.median(np.abs(r[keep] - np.median(r[keep])))
            new = np.abs(r) < 5 * max(mad, 1e-4)
            if new.sum() < 20:
                break
            keep = new
        ids.append(sid[a])
        mj.append(1e3 * np.sqrt(max(mad ** 2 - np.median(ss[keep]) ** 2, 0.0)))
    ids, mj = np.array(ids), np.array(mj)
    np.savez(f, source_id=ids, mjit=mj)
    return ids, mj


def cvar(x, lim):
    x = x[np.abs(x) < lim]
    return float(np.var(x, ddof=1))


def same_hi(name, nboot=200, seed=4, clip=8.0):
    """Одни и те же звёзды за облаком, партнёры по видимому цвету против партнёров по Teff и log g."""
    e_hi, e_lo, d_min = FIELDS[name]
    s, V, a1, b1 = pairs(name, e_hi, e_lo, d_min, match=MATCH_OBS)
    _, _, a2, b2 = pairs(name, e_hi, e_lo, d_min, match=MATCH_INTR)
    common = np.intersect1d(a1, a2)
    i1 = np.searchsorted(a1[np.argsort(a1)], common)
    i2 = np.searchsorted(a2[np.argsort(a2)], common)
    p1 = b1[np.argsort(a1)][i1]
    p2 = b2[np.argsort(a2)][i2]
    g = V[:, 1]
    lim = clip * robust_sd(np.r_[g[common], g[p1], g[p2]])
    rng = np.random.default_rng(seed)
    vh, v1, v2 = cvar(g[common], lim), cvar(g[p1], lim), cvar(g[p2], lim)
    bs = []
    for _ in range(nboot):
        j = rng.integers(0, len(common), len(common))
        bs.append([cvar(g[common][j], lim) - cvar(g[p1][j], lim), cvar(g[common][j], lim) - cvar(g[p2][j], lim),
                   cvar(g[p1][j], lim) - cvar(g[p2][j], lim)])
    bs = np.array(bs)
    return {"name": name, "n": int(len(common)), "var_hi": vh, "var_partner_colour": v1, "var_partner_teff": v2,
            "D_colour": vh - v1, "D_colour_err": float(bs[:, 0].std()), "D_teff": vh - v2, "D_teff_err": float(bs[:, 1].std()),
            "partner_diff": v1 - v2, "partner_diff_err": float(bs[:, 2].std()),
            "teff_hi": float(np.nanmedian(s["teff"][common])), "teff_partner_colour": float(np.nanmedian(s["teff"][p1])),
            "teff_partner_teff": float(np.nanmedian(s["teff"][p2]))}


def jitter_test(name, match=MATCH_INTR_J, nboot=200, seed=3, clip=8.0, key="jit"):
    e_hi, e_lo, d_min = FIELDS[name]
    s, V, a, b = pairs(name, e_hi, e_lo, d_min, match=match)
    jit = s[key]
    g = V[:, 1]
    lim = clip * robust_sd(np.r_[g[a], g[b]])
    out = {"name": name, "n_pairs": int(len(a)),
           "jitter_hi_med": float(np.median(jit[a])), "jitter_lo_med": float(np.median(jit[b]))}
    rng = np.random.default_rng(seed)
    q = np.quantile(jit[a], [0, 1 / 3, 2 / 3, 1])
    rows = []
    for k in range(3):
        m = (jit[a] >= q[k]) & (jit[a] <= q[k + 1])
        ga, gb = g[a][m], g[b][m]
        D = cvar(ga, lim) - cvar(gb, lim)
        bs = []
        for _ in range(nboot):
            j = rng.integers(0, len(ga), len(ga))
            bs.append(cvar(ga[j], lim) - cvar(gb[j], lim))
        rows.append({"jitter_med": float(np.median(jit[a][m])), "n": int(m.sum()), "D": D, "D_err": float(np.std(bs))})
    out["terciles"] = rows
    return out


def add_logdist():
    """load_joined не даёт log(dist); подмешиваем через обёртку признаков."""
    import ism_chroma
    import ism_colour_trends as ict
    orig = ict.load_joined

    def lj(name):
        s, tr = orig(name)
        s["logdist"] = np.log10(np.maximum(s["dist"], 1.0))
        s["jit_lin"] = 1e3 * np.sqrt(np.clip(tr["g_scatter"] ** 2 - tr["g_err_med"] ** 2, 0, None))
        fid, fj, fn = fast_jitter(name)
        k = np.clip(np.searchsorted(fid, s["source_id"]), 0, len(fid) - 1)
        s["jit_fast"] = np.where((fid[k] == s["source_id"]) & (fn[k] >= 10), fj[k], np.nan)
        mid, mj = mid_jitter(name)
        k = np.clip(np.searchsorted(mid, s["source_id"]), 0, len(mid) - 1)
        s["jit"] = np.where(mid[k] == s["source_id"], mj[k], np.nan)  # основная мера — дрожь дней–месяцев
        return s, tr
    ict.load_joined = lj
    ism_chroma.load_joined = lj
    globals()["load_joined"] = lj


if __name__ == "__main__":
    add_logdist()
    res = {"match": {}, "jitter": {}}
    for label, match in (("observed colour", MATCH_OBS), ("Teff+logg", MATCH_INTR), ("Teff+logg+distance", MATCH_INTR_D)):
        rr = []
        for n in FIELDS:
            r = stack(n, match=match)
            rr.append(r)
            print(f"{label:20s} {n:11s} pairs {r['n_pairs']:6d}  D_G {r['excess_var_G']:.3f}±{r['excess_var_G_err']:.3f}  "
                  f"BP/G {r['excess_bp_g']:.2f}±{r['excess_bp_g_err']:.2f}  RP/G {r['excess_rp_g']:.2f}±{r['excess_rp_g_err']:.2f}", flush=True)
        clouds = [r for r in rr if r["name"] not in ("ctrl_hilat", "orionA") and r["excess_var_G"] > 3 * r["excess_var_G_err"]]
        m, C, chi = combine(clouds)
        comb = {"clouds": [r["name"] for r in clouds], "bp_g": float(m[0]), "rp_g": float(m[1]), "cov": C.tolist(),
                "chi2_between": chi}
        print(f"  combined colour: BP/G {m[0]:.3f}±{np.sqrt(C[0, 0]):.3f}  RP/G {m[1]:.3f}±{np.sqrt(C[1, 1]):.3f}", flush=True)
        res["match"][label] = {"fields": [{k: r[k] for k in ("name", "n_pairs", "E_hi", "E_lo", "excess_var_G", "excess_var_G_err",
                                                             "excess_bp_g", "excess_bp_g_err", "excess_rp_g", "excess_rp_g_err",
                                                             "boot_cov_bp_rp")} for r in rr], "combined": comb}
    res["same_hi"] = {}
    for n in FIELDS:
        r = same_hi(n)
        res["same_hi"][n] = r
        print(f"same hi {n:11s} n {r['n']:6d}  Teff hi {r['teff_hi']:.0f}, partners {r['teff_partner_colour']:.0f} / {r['teff_partner_teff']:.0f}  "
              f"D colour-match {r['D_colour']:.3f}±{r['D_colour_err']:.3f}  D Teff-match {r['D_teff']:.3f}±{r['D_teff_err']:.3f}", flush=True)
    for label, match in (("Teff+logg+jitter", MATCH_INTR_J),):
        rr = []
        for n in FIELDS:
            r = stack(n, match=match)
            rr.append(r)
            print(f"{label:20s} {n:11s} pairs {r['n_pairs']:6d}  D_G {r['excess_var_G']:.3f}±{r['excess_var_G_err']:.3f}  "
                  f"BP/G {r['excess_bp_g']:.2f}±{r['excess_bp_g_err']:.2f}  RP/G {r['excess_rp_g']:.2f}±{r['excess_rp_g_err']:.2f}", flush=True)
        clouds = [r for r in rr if r["name"] not in ("ctrl_hilat", "orionA") and r["excess_var_G"] > 3 * r["excess_var_G_err"]]
        m, C, chi = combine(clouds)
        print(f"  combined colour: BP/G {m[0]:.3f}±{np.sqrt(C[0, 0]):.3f}  RP/G {m[1]:.3f}±{np.sqrt(C[1, 1]):.3f}", flush=True)
        res["match"][label] = {"fields": [{k: r[k] for k in ("name", "n_pairs", "E_hi", "E_lo", "excess_var_G", "excess_var_G_err",
                                                             "excess_bp_g", "excess_bp_g_err", "excess_rp_g", "excess_rp_g_err",
                                                             "boot_cov_bp_rp")} for r in rr],
                               "combined": {"clouds": [r["name"] for r in clouds], "bp_g": float(m[0]), "rp_g": float(m[1]),
                                            "cov": C.tolist(), "chi2_between": chi}}
    for n in FIELDS:
        res.setdefault("jitter_fast", {})[n] = jitter_test(n, match=MATCH_INTR + (("jit_fast", 0.3),), key="jit_fast")
        j = jitter_test(n)
        res["jitter"][n] = j
        print(f"jitter {n:11s} hi {j['jitter_hi_med']:.2f} lo {j['jitter_lo_med']:.2f} mmag | " +
              "  ".join(f"[{t['jitter_med']:.1f}: D {t['D']:.3f}±{t['D_err']:.3f}]" for t in j["terciles"]), flush=True)
    json.dump(res, open(OUT / "activity.json", "w"), indent=1)
