"""Цвет трендов по стопке: меняется ли блеск звёзд за облаком так, как его меняет пыль?

Если тренд блеска звезды за 5,5 года создан изменением столба пыли, то изменения в трёх полосах Gaia
связаны законом поглощения: ΔBP : ΔG : ΔRP = dA_BP : dA_G : dA_RP ≈ 1,4 : 1 : 0,8.
По одной звезде цвет слишком шумный, поэтому берём стопку:

1. Для каждой звезды — линейные наклоны BP, G и RP за всё время (`trends3`).
2. Пары «звезда за облаком (E > 0,5) — звезда того же поля почти без пыли» с тем же G и наблюдаемым BP−RP,
   как в `matched_test` (`ism_colour_trends.py`).
3. Робастная ковариация наклонов (BP, G, RP) в каждой группе; разность «за облаком минус без пыли» —
   вклад, который есть только за облаком. Шум измерений и общая для поля систематика в ней вычитаются.
4. Отношения взаимных ковариаций ΔC[BP,G]/ΔC[G,G] и ΔC[RP,G]/ΔC[G,G] — «цвет» избыточных трендов. Их
   сравниваем с законом поглощения для тех же звёзд (Gaia Collaboration, Babusiaux et al. 2018, табл. 1),
   с серым изменением (1 : 1 : 1) и с изменением температуры звезды (чёрное тело, тот же Teff).

Запуск: <python с numpy/scipy> scripts/ism_chroma.py trends3 NAME | stack NAME | all
"""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from ism_colour_trends import CACHE, OUT, T_REF, load_joined, robust_sd  # noqa: E402

BANDS = ("bp", "g", "rp")
# поле: (порог E «за облаком», порог E «без пыли», минимальное расстояние, пк)
FIELDS = {"ophiuchus": (0.5, 0.3, 400), "taurus": (0.5, 0.3, 400), "cra": (0.5, 0.3, 400), "lupus": (0.5, 0.3, 400),
          "chamaeleon": (0.5, 0.3, 400), "perseus": (0.5, 0.3, 400), "orionA": (0.5, 0.3, 700),
          "ctrl_hilat": (0.2, 0.1, 400),
          "uma_mbm": (0.25, 0.1, 400)}  # тучи Большой Медведицы MBM 27–29 (полупрозрачные, высокая широта)

# Закон поглощения Gaia DR2 (Babusiaux et al. 2018, A&A 616, A10, табл. 1):
# k = c1 + c2 X + c3 X² + c4 X³ + c5 A0 + c6 A0² + c7 X A0, X = (BP−RP)₀, A_полоса = k · A0
KCOEF = {"g": (0.9761, -0.1704, 0.0086, 0.0011, -0.0438, 0.0013, 0.0099),
         "bp": (1.1517, -0.0871, -0.0333, 0.0173, -0.0230, 0.0006, 0.0043),
         "rp": (0.6104, -0.0170, -0.0026, -0.0017, -0.0078, 0.00005, 0.0006)}
LAM_UM = {"bp": 0.511, "g": 0.622, "rp": 0.777}  # условные эффективные длины волн для чёрного тела


def kband(b, X, A0):
    c = KCOEF[b]
    return c[0] + c[1] * X + c[2] * X ** 2 + c[3] * X ** 3 + c[4] * A0 + c[5] * A0 ** 2 + c[6] * X * A0


def dA_dA0(b, X, A0):
    """Производная A_полоса по A0 при заданных (BP−RP)₀ и A0: малое изменение столба уже покрасневшей звезды."""
    c = KCOEF[b]
    return kband(b, X, A0) + A0 * (c[4] + 2 * c[5] * A0 + c[6] * X)


def dust_vector(bp_rp, E):
    """Ожидаемые dA_BP/dA_G и dA_RP/dA_G для звезды с наблюдаемым BP−RP и E(BP−RP)."""
    X = np.clip(bp_rp - E, -0.3, 3.0)
    A0 = E / 0.44
    for _ in range(5):  # E = (k_BP − k_RP) · A0
        A0 = E / np.maximum(kband("bp", X, A0) - kband("rp", X, A0), 0.2)
    g = dA_dA0("g", X, A0)
    return dA_dA0("bp", X, A0) / g, dA_dA0("rp", X, A0) / g


def teff_vector(teff):
    """Изменение температуры звезды (чёрное тело): d mag ∝ x eˣ/(eˣ−1), x = hc/λkT."""
    out = {}
    for b, lam in LAM_UM.items():
        x = 14388.0 / (lam * teff)
        out[b] = x * np.exp(x) / np.expm1(x)
    return out["bp"] / out["g"], out["rp"] / out["g"]


def trends3(name):
    """Линейные наклоны блеска в BP, G и RP (мag/год) с ошибками по эмпирическому разбросу."""
    ep = dict(np.load(CACHE / f"{name}_epoch.npz"))
    o = np.argsort(ep["source_id"], kind="stable")
    ep = {k: v[o] for k, v in ep.items()}
    sid = ep["source_id"]
    t = ep["g_obs_time"] / 365.25 + 2010.0 - T_REF
    mags = {b: ep[f"{b}_mag"] for b in BANDS}
    cut = np.flatnonzero(np.diff(sid)) + 1
    starts, ends = np.r_[0, cut], np.r_[cut, len(sid)]
    rows = []
    for a, b_ in zip(starts, ends):
        tt_all = t[a:b_]
        res = [sid[a]]
        for b in BANDS:
            y_all = mags[b][a:b_]
            k = np.isfinite(tt_all) & np.isfinite(y_all)
            tt, y = tt_all[k], y_all[k]
            if len(y) < 25 or np.ptp(tt) < 2.0:
                res = None
                break
            keep = np.ones(len(y), bool)
            for _ in range(3):  # отсев выбросов > 5 MAD
                A = np.c_[np.ones(keep.sum()), tt[keep]]
                coef = np.linalg.lstsq(A, y[keep], rcond=None)[0]
                r = y - (coef[0] + coef[1] * tt)
                mad = 1.4826 * np.median(np.abs(r[keep] - np.median(r[keep])))
                keep = np.abs(r) < 5 * max(mad, 1e-4)
            n = keep.sum()
            if n < 20:
                res = None
                break
            A = np.c_[np.ones(n), tt[keep]]
            coef = np.linalg.lstsq(A, y[keep], rcond=None)[0]
            r = y[keep] - A @ coef
            sig = 1.4826 * np.median(np.abs(r - np.median(r)))
            res += [coef[1], sig * np.sqrt(np.linalg.inv(A.T @ A)[1, 1])]
        if res is not None:
            rows.append(res)
    arr = np.array([r[1:] for r in rows], dtype=float)
    out = {"source_id": np.array([r[0] for r in rows], dtype=np.int64)}
    for i, b in enumerate(BANDS):
        out[f"{b}_slope"], out[f"{b}_slope_err"] = arr[:, 2 * i], arr[:, 2 * i + 1]
    np.savez(CACHE / f"{name}_trends3.npz", **out)
    return out


def rcov(V):
    """Робастная ковариация столбцов V: cov(x, y) = (sd(x+y)² − sd(x−y)²)/4, sd — по MAD."""
    n = V.shape[1]
    C = np.empty((n, n))
    for i in range(n):
        for j in range(n):
            C[i, j] = robust_sd(V[:, i]) ** 2 if i == j else (robust_sd(V[:, i] + V[:, j]) ** 2
                                                               - robust_sd(V[:, i] - V[:, j]) ** 2) / 4
    return C


def pcov(V, lim):
    """Обычная ковариация после отсечения явных выбросов (|наклон| > lim в любой полосе).
    Медианные оценки здесь не годятся: сигнал пыли тяжелохвостый, и MAD недооценивает его в G сильнее,
    чем в суммах с шумными BP/RP, — отношения ковариаций смещаются вверх."""
    k = np.all(np.abs(V) < lim, axis=1)
    return np.cov(V[k].T), int((~k).sum())


MATCH_OBS = (("phot_g_mean_mag", 0.1), ("bp_rp", 0.05))


def pairs(name, e_hi, e_lo, d_min, poe_min=5.0, seed=0, match=MATCH_OBS):
    """Пары как в matched_test: по умолчанию тот же G (±0,1) и наблюдаемый BP−RP (±0,05), без повторов.
    match — другие признаки и допуски, например истинная Teff и log g (GSP-Phot)."""
    from scipy.spatial import cKDTree
    s, _ = load_joined(name)
    t3 = dict(np.load(CACHE / f"{name}_trends3.npz"))
    o = np.argsort(t3["source_id"])
    t3 = {k: v[o] for k, v in t3.items()}
    j = np.searchsorted(t3["source_id"], s["source_id"])
    j = np.clip(j, 0, len(t3["source_id"]) - 1)
    has = t3["source_id"][j] == s["source_id"]
    V = np.full((len(j), 3), np.nan)
    for i, b in enumerate(BANDS):
        V[has, i] = 1e3 * t3[f"{b}_slope"][j[has]]  # ммаг/год
    E = s["ebpminrp"]
    base = (has & np.all(np.isfinite(V), axis=1) & (s["ipd_frac_multi_peak"] < 5) & (s["var"] != "VARIABLE")
            & (s["parallax_over_error"] > poe_min) & (s["dist"] > d_min)
            & np.all([np.isfinite(s[k]) for k, _ in match], axis=0))
    hi, lo = np.flatnonzero(base & (E > e_hi)), np.flatnonzero(base & (E < e_lo))
    X = np.column_stack([s[k] / tol for k, tol in match])
    tree = cKDTree(X[lo])
    rng = np.random.default_rng(seed)
    used = np.zeros(len(lo), bool)
    a, b = [], []
    for i in rng.permutation(hi):
        d, jj = tree.query(X[i], k=8, distance_upper_bound=1.0)
        for dd, q in zip(np.atleast_1d(d), np.atleast_1d(jj)):
            if np.isfinite(dd) and not used[q]:
                used[q] = True
                a.append(i)
                b.append(lo[q])
                break
    return s, V, np.array(a), np.array(b)


def colour_of(C):
    """«Цвет» вклада по ковариации: C[BP,G]/C[G,G] и C[RP,G]/C[G,G]."""
    return C[0, 1] / C[1, 1], C[2, 1] / C[1, 1]


def stack(name, nboot=300, seed=1, clip=8.0, match=MATCH_OBS):
    e_hi, e_lo, d_min = FIELDS[name]
    s, V, a, b = pairs(name, e_hi, e_lo, d_min, match=match)
    # порог выбросов — общий для обеих групп: clip робастных сигм по объединению пар
    lim = clip * np.array([robust_sd(np.r_[V[a, i], V[b, i]]) for i in range(3)])
    (Chi, nhi), (Clo, nlo) = pcov(V[a], lim), pcov(V[b], lim)
    dC = Chi - Clo
    rng = np.random.default_rng(seed)
    boot = []
    for _ in range(nboot):
        k = rng.integers(0, len(a), len(a))  # пары берём целиком
        ch, cl = pcov(V[a[k]], lim)[0], pcov(V[b[k]], lim)[0]
        d = ch - cl
        boot.append([*colour_of(d), d[1, 1], *colour_of(cl), d[0, 0], d[2, 2]])
    boot = np.array(boot)
    dv = np.array(dust_vector(s["bp_rp"][a], s["ebpminrp"][a]))
    teff = s["teff"][a]
    tv = np.array(teff_vector(np.where(np.isfinite(teff), teff, 6000.0)))
    rob = rcov(V[a]) - rcov(V[b])
    return {"name": name, "n_pairs": int(len(a)), "clipped_hi": nhi, "clipped_lo": nlo,
            "E_hi": float(np.median(s["ebpminrp"][a])), "E_lo": float(np.median(s["ebpminrp"][b])),
            "cov_hi": Chi.tolist(), "cov_lo": Clo.tolist(), "dcov": dC.tolist(),
            "excess_var_G": float(dC[1, 1]), "excess_var_G_err": float(np.std(boot[:, 2])),
            "excess_var_BP": float(dC[0, 0]), "excess_var_BP_err": float(np.std(boot[:, 5])),
            "excess_var_RP": float(dC[2, 2]), "excess_var_RP_err": float(np.std(boot[:, 6])),
            "excess_bp_g": float(colour_of(dC)[0]), "excess_bp_g_err": float(np.std(boot[:, 0])),
            "excess_rp_g": float(colour_of(dC)[1]), "excess_rp_g_err": float(np.std(boot[:, 1])),
            "base_bp_g": float(colour_of(Clo)[0]), "base_bp_g_err": float(np.std(boot[:, 3])),
            "base_rp_g": float(colour_of(Clo)[1]), "base_rp_g_err": float(np.std(boot[:, 4])),
            "robust_mad_bp_g": float(colour_of(rob)[0]), "robust_mad_rp_g": float(colour_of(rob)[1]),
            "dust_bp_g": float(np.median(dv[0])), "dust_rp_g": float(np.median(dv[1])),
            "teff_bp_g": float(np.median(tv[0])), "teff_rp_g": float(np.median(tv[1])),
            "teff_med": float(np.nanmedian(teff)),
            "boot_cov_bp_rp": np.cov(boot[:, :2].T).tolist()}


def combine(res, keys=("excess_bp_g", "excess_rp_g")):
    """Обобщённое среднее по облакам с полной 2×2 ковариацией бутстрепа (знаменатель общий)."""
    W, Wy = np.zeros((2, 2)), np.zeros(2)
    for r in res:
        Ci = np.linalg.inv(np.array(r["boot_cov_bp_rp"]))
        W += Ci
        Wy += Ci @ np.array([r[keys[0]], r[keys[1]]])
    C = np.linalg.inv(W)
    m = C @ Wy
    chi = sum(float((np.array([r[keys[0]], r[keys[1]]]) - m) @ np.linalg.inv(np.array(r["boot_cov_bp_rp"]))
                    @ (np.array([r[keys[0]], r[keys[1]]]) - m)) for r in res)
    return m, C, chi


def chi2_to(m, C, v):
    d = m - np.array(v)
    return float(d @ np.linalg.inv(C) @ d)


CLIP = 8.0

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode.startswith("clip="):
        CLIP = float(mode[5:])
        sys.argv.pop(1)
        mode = sys.argv[1]
    names = list(FIELDS) if sys.argv[2:] == ["all"] or mode == "all" else sys.argv[2:]
    if mode == "trends3":
        for nm in names:
            if (CACHE / f"{nm}_trends3.npz").exists():
                continue
            out = trends3(nm)
            print(nm, len(out["source_id"]), "stars", flush=True)
    elif mode in ("stack", "all"):
        res = []
        for nm in names:
            r = stack(nm, clip=CLIP)
            res.append(r)
            print(f"{nm:11s} pairs {r['n_pairs']:6d}  excess var G {r['excess_var_G']:.3f}±{r['excess_var_G_err']:.3f}"
                  f"  BP/G {r['excess_bp_g']:.2f}±{r['excess_bp_g_err']:.2f}  RP/G {r['excess_rp_g']:.2f}±{r['excess_rp_g_err']:.2f}"
                  f"  | dust {r['dust_bp_g']:.2f} {r['dust_rp_g']:.2f}  Teff {r['teff_bp_g']:.2f} {r['teff_rp_g']:.2f}"
                  f"  | base {r['base_bp_g']:.2f} {r['base_rp_g']:.2f}", flush=True)
        if mode == "all" or sys.argv[2:] == ["all"]:
            clouds = [r for r in res if r["name"] not in ("ctrl_hilat", "orionA")]
            m, C, chi = combine(clouds)
            dust = np.median([[r["dust_bp_g"], r["dust_rp_g"]] for r in clouds], axis=0)
            teff = np.median([[r["teff_bp_g"], r["teff_rp_g"]] for r in clouds], axis=0)
            comb = {"clouds": [r["name"] for r in clouds], "bp_g": m[0], "rp_g": m[1], "cov": C.tolist(),
                    "chi2_between_clouds": chi, "dof": 2 * (len(clouds) - 1),
                    "dust": dust.tolist(), "teff": teff.tolist(),
                    "chi2_dust": chi2_to(m, C, dust), "chi2_teff": chi2_to(m, C, teff),
                    "chi2_grey": chi2_to(m, C, (1.0, 1.0))}
            print(json.dumps(comb, indent=1))
            json.dump({"fields": res, "combined": comb}, open(OUT / "chroma.json", "w"), indent=1)
