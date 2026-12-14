"""Отдельные пылевые события у звёзд за облаками (восемнадцатая часть REPORT.md).
Хвост распределения (двенадцатая часть) — немногие звёзды с крупными изменениями пылевого цвета. Здесь они
выбираются поштучно и описываются: амплитуда, цвет изменений, форма (тренд или провал/подъём с возвратом),
характерное время τ и размер сгустка Δx = v·d_облака·τ.
Отбор: SF_G на интервале ~4 года (бин 8, линейная оценка, кэш sf4ms) выше 99,5-го процентиля партнёров того же
облака, и шум каждой звезды мал. Та же процедура на партнёрах даёт число ложных.
Кривая: G, BP, RP по 60-суточным окнам (медианы). Цвет: Cov(ΔBP, ΔG) / (Var(ΔG) − шум) и так же для RP, по окнам (простой наклон
занижается шумом G). Пыль: 1,33 / 0,75; пятна и пульсации — ближе к 1,1–1,2 / 0,8–0,85 (одиннадцатая часть).
Выход: dust_events.json (каталог) и dust_events.png (лучшие кривые)."""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402

BIN = 8
WIN = 60.0


def lightcurve(ep, sid):
    m = ep["source_id"] == sid
    t = ep["g_obs_time"][m].astype(float)
    g, bp, rp = (ep[k][m].astype(float) for k in ("g_mag", "bp_mag", "rp_mag"))
    ok = np.isfinite(t) & np.isfinite(g) & np.isfinite(bp) & np.isfinite(rp)
    t, g, bp, rp = t[ok], g[ok], bp[ok], rp[ok]
    if len(t) < 20:
        return None
    w = np.floor((t - t.min()) / WIN).astype(int)
    rows = []
    for k in np.unique(w):
        q = w == k
        if q.sum() >= 3:
            rows.append((np.median(t[q]), np.median(g[q]), np.median(bp[q]), np.median(rp[q]), q.sum(),
                         1.4826 * np.median(np.abs(g[q] - np.median(g[q]))) / np.sqrt(q.sum())))
    return np.array(rows) if len(rows) >= 8 else None


def describe(L, v_aupy):
    t, g, bp, rp = L[:, 0] / 365.25, 1e3 * L[:, 1], 1e3 * L[:, 2], 1e3 * L[:, 3]
    dg, db, dr = g - np.median(g), bp - np.median(bp), rp - np.median(rp)
    # наклоны без смещения шумом G: Cov(ΔX, ΔG) / (Var(ΔG) − средний квадрат ошибки окна по G); шум BP/RP Cov не смещает
    vg = np.var(dg) - np.mean((1e3 * L[:, 5]) ** 2)
    sb = float(np.mean((dg - dg.mean()) * (db - db.mean())) / vg) if vg > 0 else np.nan
    sr = float(np.mean((dg - dg.mean()) * (dr - dr.mean())) / vg) if vg > 0 else np.nan
    snr = float(vg / max(np.mean((1e3 * L[:, 5]) ** 2), 1e-9))
    amp = float(np.ptp(g))
    lin = np.polyval(np.polyfit(t, g, 1), t)
    res_lin = g - lin
    frac_trend = 1 - np.var(res_lin) / max(np.var(g), 1e-9)  # доля дисперсии, объяснённая линейным трендом
    i = int(np.argmax(np.abs(res_lin)))
    h = np.abs(res_lin) >= 0.5 * abs(res_lin[i])
    j0 = i
    while j0 > 0 and h[j0 - 1]:
        j0 -= 1
    j1 = i
    while j1 < len(h) - 1 and h[j1 + 1]:
        j1 += 1
    tau = float(t[j1] - t[j0] + WIN / 365.25)
    edge = j0 == 0 or j1 == len(h) - 1
    return {"var_snr": snr, "var_g": float(vg), "cov_bg": float(np.mean((dg - dg.mean()) * (db - db.mean()))),
            "cov_rg": float(np.mean((dg - dg.mean()) * (dr - dr.mean()))), "amp_G_mmag": amp, "slope_BP_G": float(sb), "slope_RP_G": float(sr), "trend_share": float(frac_trend),
            "event_peak_mmag": float(res_lin[i]), "event_sign": "fainter" if res_lin[i] > 0 else "brighter", "tau_yr": tau,
            "tau_open": bool(edge), "size_au": float(tau * v_aupy), "span_yr": float(np.ptp(t))}


def run():
    cat, fp = [], {}
    for n in S.CLOUD:
        s, V, a, b = S.pairs(n, *S.FIELDS[n], match=S.MATCH)
        z = np.load(S.CACHE / f"{n}_sf4ms.npz")
        o = np.argsort(z["source_id"])
        zid, R = z["source_id"][o], z["r"][o]

        def get(ix):
            j = np.clip(np.searchsorted(zid, s["source_id"][ix]), 0, len(zid) - 1)
            return np.where(zid[j] == s["source_id"][ix], R[j, BIN, 0], np.nan)
        fa, fb = get(a), get(b)
        thr = np.nanpercentile(fb, 99.5)
        sel_a, sel_b = a[fa > thr], b[fb > thr]
        fp[n] = {"thr_mmag2": float(thr), "n_behind": int(len(sel_a)), "n_partner": int(len(sel_b)), "n_pairs": int(len(a))}
        (px, py), dc = S.CLOUD[n]
        ep = np.load(S.CACHE / f"{n}_epoch.npz")
        for role, sel, sfv in (("behind", sel_a, fa[fa > thr]), ("partner", sel_b, fb[fb > thr])):
            for i, sfi in zip(sel, sfv):
                sid = int(s["source_id"][i])
                L = lightcurve(ep, sid)
                if L is None:
                    continue
                v = float(np.hypot(s["pmra"][i] - px, s["pmdec"][i] - py))
                d = describe(L, v * dc * 1e-3)
                d.update({"cloud": n, "role": role, "source_id": sid, "G": float(s["phot_g_mean_mag"][i]), "E": float(s["ebpminrp"][i]),
                          "dist_pc": float(s["dist"][i]), "v_rel_masyr": v, "sf4yr_mmag2": float(sfi)})
                cat.append(d)
        print(f"{n:11s} порог {thr:.0f} ммаг²: за облаком {len(sel_a)}, партнёров {len(sel_b)} (ожидается ~{0.005 * len(a):.0f})", flush=True)
    return cat, fp


def is_dust(d):
    return 1.1 <= d["slope_BP_G"] <= 1.6 and 0.55 <= d["slope_RP_G"] <= 0.9


if __name__ == "__main__":
    cat, fp = run()
    for role in ("behind", "partner"):
        c = [d for d in cat if d["role"] == role]
        nd = sum(is_dust(d) for d in c)
        print(f"{role}: {len(c)} звёзд, с пылевым цветом {nd}; медиана наклонов BP/G {np.median([d['slope_BP_G'] for d in c]):.2f}, "
              f"RP/G {np.median([d['slope_RP_G'] for d in c]):.2f}; провал/подъём (не тренд) {sum(d['trend_share'] < 0.5 for d in c)}")
    agg = {}
    for role in ("behind", "partner"):
        c = [d for d in cat if d["role"] == role and np.isfinite(d["var_g"])]
        agg[role] = {k: float(np.sum([d[k] for d in c])) for k in ("var_g", "cov_bg", "cov_rg")}
        agg[role]["n"] = len(c)
    # на одну звезду: за облаком минус партнёры (их доля ~ ложные отборы, ~20%)
    ex = {k: agg["behind"][k] / agg["behind"]["n"] - agg["partner"][k] / agg["partner"]["n"] * (agg["partner"]["n"] / agg["behind"]["n"])
          for k in ("var_g", "cov_bg", "cov_rg")}
    print("суммарный цвет: за облаком BP/G {:.2f} RP/G {:.2f}; партнёры {:.2f} / {:.2f}; избыток (за облаком − ожидаемые ложные) {:.2f} / {:.2f}".format(
        agg["behind"]["cov_bg"] / agg["behind"]["var_g"], agg["behind"]["cov_rg"] / agg["behind"]["var_g"],
        agg["partner"]["cov_bg"] / agg["partner"]["var_g"], agg["partner"]["cov_rg"] / agg["partner"]["var_g"],
        ex["cov_bg"] / ex["var_g"], ex["cov_rg"] / ex["var_g"]))
    ev = [d for d in cat if d["role"] == "behind" and is_dust(d) and d["trend_share"] < 0.5 and not d["tau_open"]]
    print(f"замкнутые пылевые события за облаком: {len(ev)}; τ медиана {np.median([d['tau_yr'] for d in ev]) if ev else np.nan:.2f} года, "
          f"размер медиана {np.median([d['size_au'] for d in ev]) if ev else np.nan:.1f} а.е.; знак: тускнее {sum(d['event_sign'] == 'fainter' for d in ev)}, ярче {sum(d['event_sign'] == 'brighter' for d in ev)}")
    evp = [d for d in cat if d["role"] == "partner" and is_dust(d) and d["trend_share"] < 0.5 and not d["tau_open"]]
    print(f"то же у партнёров: {len(evp)}")
    json.dump({"selection": fp, "aggregate": agg, "catalogue": cat}, open(S.OUT / "dust_events.json", "w"), indent=1)
