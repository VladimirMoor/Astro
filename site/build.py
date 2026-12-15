"""Собирает данные для сайта из результатов исследований: site/data/charts.json и картинки в site/img/.

Запуск из корня репозитория: python3 site/build.py  (нужен Python с PyYAML).
"""
import csv
import json

import numpy as np
import math
import pathlib
import shutil

ROOT = pathlib.Path(__file__).resolve().parents[1]
SITE = ROOT / "site"
EXO = ROOT / "exoplanets" / "results"
MM = ROOT / "mirror-matter"

CLOUDS = [  # имя, подпись ru/en, цвет, маркер
    ("ophiuchus", "Змееносец", "Ophiuchus", "#338ced", "circle"),
    ("taurus", "Телец", "Taurus", "#e76624", "square"),
    ("cra", "Южная Корона", "Corona Australis", "#00a888", "diamond"),
    ("lupus", "Волк", "Lupus", "#e24d8b", "triangle"),
    ("chamaeleon", "Хамелеон", "Chamaeleon", "#d28e05", "triangle-down"),
    ("perseus", "Персей", "Perseus", "#9887ef", "cross"),
    ("orionA", "Орион A", "Orion A", "#0aac23", "x"),
]
DIST = {"ophiuchus": 139, "taurus": 140, "cra": 152, "lupus": 155, "chamaeleon": 190, "perseus": 300, "orionA": 400}
CTRL = ("ctrl_hilat", "контроль без пыли", "dust-free control", "#9aa3b5", "ring")


def L(ru, en):
    return {"ru": ru, "en": en}


def rnd(x, n=4):
    return None if x is None or (isinstance(x, float) and not math.isfinite(x)) else round(float(x), n)


def dust():
    d = EXO / "ism_trends"
    env_series, dx_series, dots = [], [], []
    for name, ru, en, col, mk in CLOUDS + [CTRL]:
        env = json.load(open(d / f"{name}_env.json"))["env"]
        env_series.append({"name": L(f"{ru}, {DIST[name]} пк" if name in DIST else ru, f"{en}, {DIST[name]} pc" if name in DIST else en),
                           "color": col, "marker": mk, "line": name != CTRL[0], "hollow": name == CTRL[0],
                           "points": [[rnd(r["Eenv_med"], 3), rnd(r["excess"]), rnd(r["excess_err"]), r["n"]] for r in env]})
        rows = json.load(open(d / f"{name}_dx.json"))
        pick = None
        for e0 in ((0.0,) if name == CTRL[0] else (0.6, 0.35)):
            for d0 in (300.0, 700.0, 900.0):
                rr = [r for r in rows if r["E"][0] == e0 and r["d"][0] == d0]
                if rr:
                    pick = rr
                    break
            if pick:
                break
        if pick:
            dx_series.append({"name": L(ru, en), "color": col, "marker": mk, "line": True, "hollow": name == CTRL[0],
                              "dash": name == CTRL[0],
                              "points": [[rnd(r["dx_au"], 2), rnd(r["excess"]), rnd(r["excess_err"]), r["n"]] for r in pick]})
        m = json.load(open(d / f"{name}_matched.json"))
        dots.append({"name": L(ru, en), "color": col, "marker": mk, "hollow": name == CTRL[0], "v": rnd(m["ratio"], 3),
                     "e": rnd(m["ratio_err"], 3), "n": m["n_pairs"]})
    ch = json.load(open(d / "chroma.json"))
    comb, byname = ch["combined"], {r["name"]: r for r in ch["fields"]}
    chroma = []
    for name, ru, en, col, mk in CLOUDS:
        if name not in comb["clouds"]:
            continue
        r = byname[name]
        chroma.append({"name": L(ru, en), "color": col, "marker": mk,
                       "points": [[rnd(r["excess_rp_g"], 3), rnd(r["excess_bp_g"], 3), rnd(r["excess_bp_g_err"], 3), r["n_pairs"], rnd(r["excess_rp_g_err"], 3)]]})
    chroma.append({"name": L("тренды звёзд без пыли", "trends of dust-free stars"), "color": "#8890b5", "marker": "circle", "hollow": True,
                   "points": [[rnd(byname[n]["base_rp_g"], 3), rnd(byname[n]["base_bp_g"], 3), None] for n in comb["clouds"]]})
    chroma.append({"name": L("среднее шести облаков", "mean of six clouds"), "color": "#ffffff", "marker": "circle", "r": 7,
                   "points": [[rnd(comb["rp_g"], 3), rnd(comb["bp_g"], 3), rnd(comb["cov"][0][0] ** 0.5, 3), None, rnd(comb["cov"][1][1] ** 0.5, 3)]]})
    chroma.append({"name": L("пыль (закон поглощения)", "dust (extinction law)"), "color": "#ffffff", "marker": "cross", "r": 9,
                   "points": [[rnd(comb["dust"][1], 3), rnd(comb["dust"][0], 3), None]]})
    sm = json.load(open(d / "star_colours.json"))["models"]
    for key, ru, en, mk in (("heating/cooling (Gaia colours)", "нагрев/остывание звезды", "stellar heating/cooling", "square"),
                            ("spots kappa=0.8", "холодные пятна", "cool starspots", "triangle-down"),
                            ("spots kappa=1.1", "горячие факелы", "hot faculae", "diamond")):
        chroma.append({"name": L(ru, en), "color": "#c3c8de", "marker": mk, "hollow": key != "heating/cooling (Gaia colours)", "r": 7,
                       "points": [[rnd(sm[key]["rp_g"], 3), rnd(sm[key]["bp_g"], 3), None]]})
    chroma.append({"name": L("серое изменение (без цвета)", "grey change (no colour)"), "color": "#c3c8de", "marker": "x", "r": 8,
                   "points": [[1.0, 1.0, None]]})
    fx = json.load(open(d / "dx_fit_teff.json"))  # пары той же G, Teff, log g; подгонка с амплитудой на бин E
    tests = json.load(open(d / "dx_fit_tests_teff.json"))
    fa = fx["fit_groups"]
    beta = fa["beta"]
    dxfit = []
    for name, ru, en, col, mk in CLOUDS:
        rr = sorted([r for r in fx["cells"] if r["name"] == name], key=lambda r: r["dx"])
        if not rr:
            continue
        pts = []
        for r in rr:
            nrm = fa["A"][f"{name}|{r['e_bin']}"]
            pts.append([rnd(r["dx"], 2), rnd(r["D"] / nrm, 3), rnd(r["D_err"] / nrm, 3), r["n"]])
        dxfit.append({"name": L(ru, en), "color": col, "marker": mk, "points": pts})
    a_med = float(np.median(list(fa["A"].values())))
    cpts = sorted([[rnd(r["dx"], 2), rnd(r["D"] / a_med, 3), rnd(r["D_err"] / a_med, 3), r["n"]]
                   for rr in tests["control_cells"].values() for r in rr if r["dx"] <= 32], key=lambda q: q[0])
    dxfit.append({"name": L("поле без пыли", "dust-free field"), "color": "#9aa3b5", "marker": "circle", "hollow": True, "points": cpts})
    xs = [1.5 + 0.5 * k for k in range(62)]
    dxfit.append({"name": L(f"подгонка: β = {beta:.2f} ± {fa['beta_err']:.2f}".replace(".", ","), f"fit: β = {beta:.2f} ± {fa['beta_err']:.2f}"),
                  "color": "#ffffff", "line": True, "model": True, "points": [[x, rnd((x / 15) ** (2 * beta), 3), None] for x in xs]})
    dxfit.append({"name": L("колмогоровская турбулентность, β = 5/6", "Kolmogorov turbulence, β = 5/6"), "color": "#c3c8de", "line": True,
                  "model": True, "dash": True, "points": [[x, rnd((x / 15) ** (5 / 3), 3), None] for x in xs]})
    dxfit.append({"name": L("газ HI по пульсарам, β = 0,375", "HI gas from pulsars, β = 0.375"), "color": "#7d84a8", "line": True,
                  "model": True, "dash": True, "points": [[x, rnd((x / 15) ** 0.75, 3), None] for x in xs]})
    sfj = json.load(open(d / "sf_final.json"))
    fs = sfj["fit_dx_lag0.3"]
    sfser = []
    for g, ru, en, col, mk in ((0, "медленные звёзды", "slow stars", "#338ced", "circle"), (1, "средние", "medium", "#d28e05", "square"),
                               (2, "быстрые", "fast stars", "#e24d8b", "triangle")):
        rr = sorted([r for r in sfj["cells"] if r["group"] == g and r["lag"] >= 0.3], key=lambda r: r["dx"])
        sfser.append({"name": L(ru, en), "color": col, "marker": mk, "r": 4,
                      "points": [[rnd(r["dx"], 2), rnd(r["D"] / fs["A"][r["name"]], 3), rnd(r["D_err"] / fs["A"][r["name"]], 3), r["n"]] for r in rr]})
    xs2 = [0.3 + 0.3 * k for k in range(72)]
    sfser.append({"name": L(f"(Δx/15)^(2β), β = {fs['slope']:.2f}".replace(".", ","), f"(Δx/15)^(2β), β = {fs['slope']:.2f}"),
                  "color": "#ffffff", "line": True, "model": True, "points": [[x, rnd((x / 15) ** (2 * fs["slope"]), 3), None] for x in xs2]})
    yl = L("собственный разброс трендов блеска, ммаг/год", "intrinsic spread of brightness trends, mmag/yr")
    return {
        "dust_chroma": {"type": "xy", "height": 420, "x": {"label": L("ΔRP / ΔG: насколько меняется красная полоса относительно G", "ΔRP / ΔG: change in the red band relative to G"), "min": 0.2, "max": 1.15},
                        "y": {"label": L("ΔBP / ΔG: синяя полоса относительно G", "ΔBP / ΔG: blue band relative to G"), "min": 0.2, "max": 2.1},
                        "series": chroma, "xfmt": 2, "yfmt": 2,
                        "tip": L("{name}: синяя/G {y} ± {e}, красная/G {x} ± {ex}", "{name}: blue/G {y} ± {e}, red/G {x} ± {ex}")},
        "dust_env": {"type": "xy", "x": {"label": L("покраснение облака вокруг звезды E(BP−RP)", "extinction of the surrounding cloud E(BP−RP)"), "min": 0, "max": 1.15},
                     "y": {"label": yl, "min": 0, "max": 1.9}, "series": env_series,
                     "xfmt": 2, "yfmt": 2, "tip": L("{name}: E = {x}, разброс {y} ± {e} ммаг/год, звёзд {n}", "{name}: E = {x}, spread {y} ± {e} mmag/yr, {n} stars")},
        "dust_sf": {"type": "xy", "height": 400, "x": {"label": L("сдвиг луча в облаке за интервал между наблюдениями, а.е.", "sightline shift through the cloud between two observations, AU"), "min": 0, "max": 22},
                    "y": {"label": L("вклад пыли (1 при 15 а.е.)", "dust contribution (1 at 15 AU)"), "min": -0.2, "max": 2.4},
                    "series": sfser, "xfmt": 1, "yfmt": 2,
                    "tip": L("{name}: Δx = {x} а.е., вклад {y} ± {e}, пар {n}", "{name}: Δx = {x} AU, contribution {y} ± {e}, {n} pairs")},
        "dust_dx": {"type": "xy", "height": 400, "x": {"label": L("смещение луча зрения в облаке за 5,5 года Δx, а.е.", "sightline shift through the cloud in 5.5 yr Δx, AU"), "min": 0, "max": 32},
                    "y": {"label": L("вклад пыли (1 при Δx = 15 а.е.)", "dust contribution (1 at Δx = 15 AU)"), "min": -0.3, "max": 3.0},
                    "series": dxfit, "xfmt": 1, "yfmt": 2,
                    "tip": L("{name}: Δx = {x} а.е., вклад {y} ± {e}, пар {n}", "{name}: Δx = {x} AU, contribution {y} ± {e}, {n} pairs")},
        "dust_ratio": {"type": "dots", "items": dots, "ref": 1.0, "min": 0.5, "max": 3.7,
                       "x": {"label": L("во сколько раз тренды сильнее у звёзд за облаком, чем у пар без пыли с тем же блеском и цветом",
                                        "how many times stronger the trends are behind the cloud than in dust-free pairs of the same brightness and colour")},
                       "tip": L("{name}: {v} ± {e} ({n} пар)", "{name}: {v} ± {e} ({n} pairs)")},
    }


def read_csv(p):
    with open(p) as f:
        return list(csv.DictReader(f))


def oc_kepler(path, unit, flags=("ok",)):
    pts = []
    for r in read_csv(path):
        if r["flag"] in flags and r["oc"] not in ("", "nan"):
            t = float(r["tc"])
            pts.append([rnd(2009.0 + (t + 2454833 - 2454832.5) / 365.25 - 0.0, 3), rnd(float(r["oc"]) * unit, 3), rnd(float(r["tc_err"]) * unit, 3)])
    return pts


def bkjd_year(t):
    # BKJD = BJD - 2454833; JD 2451545.0 = 2000.0
    return 2000.0 + (t + 2454833.0 - 2451545.0) / 365.25


def oc_series(path, unit, flags=("ok",), oc_col="oc", err_col="tc_err", t_col="tc"):
    pts = []
    for r in read_csv(path):
        if flags and r.get("flag") not in flags:
            continue
        try:
            t, oc, e = float(r[t_col]), float(r[oc_col]), float(r[err_col])
        except (ValueError, KeyError):
            continue
        if math.isfinite(oc) and math.isfinite(e):
            pts.append([rnd(bkjd_year(t), 3), rnd(oc * unit, 3), rnd(e * unit, 3)])
    return pts


RU_LABELS = {
    "N-body + light-time model (0.10 Msun, retrograde; between the missions a prediction)": "модель N-тел + световое время (0,10 M☉, обратная орбита; между миссиями — прогноз)",
    "Kepler primary eclipses (81)": "главные затмения Kepler (81)",
    "TESS 2024 (one point per sector, 3-4 eclipses)": "TESS 2024 (точка на сектор, 3–4 затмения)",
    "Kepler primary eclipses (245, bins of 10)": "главные затмения Kepler (245, по 10)",
    "Kepler secondary eclipses (103 pairs, bins of 6)": "вторичные затмения Kepler (103 пары, по 6)",
    "TESS QLP (each point 6-24 eclipses)": "TESS QLP (6–24 затмения на точку)",
}


def skydex_series(name):
    """Ряды данных графика из нашей записи Skydex (те же точки, что в опубликованной записи)."""
    import yaml
    txt = (EXO / "skydex" / f"{name}.md").read_text()
    front = yaml.safe_load(txt.split("\n---", 1)[0].lstrip("-\n"))
    return front, front["viewer_data"]["plot"]


def kepler():
    out = {}
    summ = json.load(open(EXO / "kepler603" / "K00564.01" / "summary.json"))
    t0, P = summ["t0_bkjd"], summ["period"]

    ours_raw = [(float(r["tc"]), float(r["tc_err"])) for r in read_csv(EXO / "kepler603" / "K00564.01" / "transit_times.csv") if r["flag"] == "ok"]
    hol_raw = [(float(r["tc"]), float(r["err"])) for r in read_csv(EXO / "kepler603" / "holczer_564.01.csv")]
    # одна линейная эфемерида по всем моментам (взвешенный МНК), O−C в часах
    allp = ours_raw + hol_raw
    E = [round((t - t0) / P) for t, _ in allp]
    w = [1 / e ** 2 for _, e in allp]
    sw, se, st = sum(w), sum(wi * ei for wi, ei in zip(w, E)), sum(wi * t for wi, (t, _) in zip(w, allp))
    see, set_ = sum(wi * ei * ei for wi, ei in zip(w, E)), sum(wi * ei * t for wi, ei, (t, _) in zip(w, E, allp))
    P1 = (sw * set_ - se * st) / (sw * see - se * se)
    T1 = (st - P1 * se) / sw

    def oc_h(t):
        return (t - (T1 + round((t - T1) / P1) * P1)) * 24.0
    ours = [[rnd(bkjd_year(t), 3), rnd(oc_h(t), 2), rnd(e * 24, 2)] for t, e in ours_raw]
    hol = [[rnd(bkjd_year(t), 3), rnd(oc_h(t), 2), rnd(e * 24, 2)] for t, e in hol_raw]
    out["k603_oc"] = {"type": "xy", "x": {"label": L("год", "year"), "min": 2009.2, "max": 2013.5, "ticks": [2010, 2011, 2012, 2013]},
                      "y": {"label": L("время транзита минус линейное расписание, ч", "transit time minus linear ephemeris, h")},
                      "series": [{"name": L("Holczer et al. 2016", "Holczer et al. 2016"), "color": "#e76624", "marker": "diamond", "line": False, "points": hol},
                                 {"name": L("наши измерения (Kepler)", "this work (Kepler)"), "color": "#338ced", "marker": "circle", "line": False, "points": ours}],
                      "xfmt": 2, "yfmt": 1, "tip": L("{name}, {x}: {y} ± {e} ч", "{name}, {x}: {y} ± {e} h")}
    cols = ["#338ced", "#d28e05", "#e76624"]
    marks = ["circle", "square", "diamond"]
    for key, name in (("k190_oc", "koi-190-retrograde-third-star"), ("k6017_oc", "koi-6017-third-body")):
        _, plot = skydex_series(name)
        ser, k = [], 0
        for srs in plot["series"]:
            is_line = srs.get("style") == "line"
            ser.append({"name": L(RU_LABELS.get(srs["label"], srs["label"]), srs["label"]), "color": "#9aa3b5" if is_line else cols[k % 3],
                        "marker": None if is_line else marks[k % 3], "line": is_line, "model": is_line,
                        "points": [[rnd(q[0], 4), rnd(q[1], 2), rnd(q[2], 2) if len(q) > 2 and not is_line else None] for q in srs["points"]]})
            if not is_line:
                k += 1
        if key == "k6017_oc":  # прогноз параболы, подогнанной только по Kepler, на моменты сезонов TESS
            tx = [q[0] for q in ser[-1]["points"]]
            ser.append({"name": L("прогноз параболы Kepler", "Kepler-only parabola prediction"), "color": "#e24d8b", "marker": "triangle-down",
                        "hollow": True, "line": False, "points": [[x, y, None] for x, y in zip(tx, (-81, -137, -201))]})
        out[key] = {"type": "xy", "x": {"label": L("год", "year")},
                    "y": {"label": L("время затмения минус линейное расписание, мин", "eclipse time minus linear ephemeris, min")},
                    "series": ser, "xfmt": 2, "yfmt": 1, "tip": L("{name}, {x}: {y} ± {e} мин", "{name}, {x}: {y} ± {e} min")}
    return out


def gaia():
    rows = read_csv(EXO / "gaia_dr4" / "accel_hosts" / "planet_hosts_accel.csv")
    r = next(x for x in rows if "Kepler-1130" in x["names"])
    ar, ad = float(r["acceleration_ra"]), float(r["acceleration_dec"])
    era, ede = float(r["acceleration_ra_error"]), float(r["acceleration_dec_error"])
    comp = [x for x in read_csv(EXO / "gaia_dr4" / "accel_hosts" / "furlan17_companions.csv") if x["KOI"] == "2169"]
    return {"k1130": {"type": "vector", "acc": [ar, ad], "acc_err": [era, ede],
                      "acc_pa": rnd(math.degrees(math.atan2(ar, ad)) % 360, 1),
                      "acc_mag": rnd(math.hypot(ar, ad), 3),
                      "companions": [{"sep": float(c["Sep"]), "pa": float(c["PA"])} for c in comp]}}


IMAGES = {
    "ism_trends.png": EXO / "ism_trends" / "ism_trends.png",
    "taurus_top_lightcurves.png": EXO / "ism_trends" / "taurus_top_lightcurves.png",
    "k603_fig1_oc.png": EXO / "kepler603" / "paper" / "fig1_oc.png",
    "k603_fig4_forecast.png": EXO / "kepler603" / "paper" / "fig4_forecast_v2.png",
    "k603_dynamics_fit.png": EXO / "kepler603" / "dynamics_fit.png",
    "koi190_fig1.png": EXO / "fp_ss_shallow" / "K00190.01" / "note" / "fig1.png",
    "koi6017_oc_kepler_tess.png": EXO / "fp_ss_shallow" / "K06017.01" / "oc_kepler_tess.png",
    "kepler74_oc_models.png": EXO / "kepler74" / "oc_models.png",
    "koi2677.png": EXO / "gaia_dr4" / "koi_hosts" / "kepler_K02677.01.png",
    "koi5850.png": EXO / "gaia_dr4" / "koi_hosts" / "kepler_K05850.01.png",
    "k2bd_limits.png": EXO / "k2_young_bd" / "note" / "fig_limits.png",
    "ttv_sensitivity.png": EXO / "single_events" / "injection_nokoi_quiet2" / "sensitivity.png",
    "mm_summary_cmd.png": MM / "figures" / "summary_dr4_cmd.png",
    "mm_epsilon_limits.png": MM / "figures" / "epsilon_limits.png",
    "mm_bondi_limits.png": MM / "figures" / "bondi_limits.png",
    "mm_mirror_wd.png": MM / "figures" / "mirror_wd.png",
}


def cosmic():
    """Избыток доли симметричных ячеек при том же числе граней: галактики SDSS, проверки и модельные процессы."""
    d = ROOT / "cosmic-web" / "data"
    rb = json.loads((d / "robustness.json").read_text())
    lum = json.loads((d / "robustness_lum.json").read_text())
    ln = json.loads((d / "robustness_lognormal.json").read_text())
    G, T, M, R, P = "#338ced", "#00a888", "#9aa3b5", "#e76624", "#8a63d2"

    um = json.loads((d / "robustness_um.json").read_text())
    ump = json.loads((d / "robustness_um_pooled.json").read_text())  # объединённый эталон
    gp = json.loads((d / "robustness_groups_pooled.json").read_text())

    def nbody(ru, en, e, n):
        return {"name": L(ru, en), "v": rnd(100 * e["excess_sym"], 2), "e": rnd(100 * e["err"], 2), "n": n,
                "color": P, "marker": "square", "hollow": False}

    def mock(ru, en, name):  # логнормальный ΛCDM-мок: сводка по зёрнам
        s = ln["summary"][name]
        n = sum(r["cells"] for k, r in ln["runs"].items() if k.rsplit("_seed", 1)[0] == name)
        return {"name": L(ru, en), "v": rnd(100 * s["excess_sym"], 2), "e": rnd(100 * s["err"], 2), "n": n,
                "color": P, "marker": "triangle", "hollow": False}

    def it(ru, en, r, color, marker="circle", hollow=False, key="vs_random"):
        e = r[key]
        return {"name": L(ru, en), "v": rnd(100 * e["excess_sym"], 2), "e": rnd(100 * e["err"], 2), "n": r["cells"],
                "color": color, "marker": marker, "hollow": hollow}
    items = [
        it("SDSS, M < −20,55", "SDSS, M < −20.55", lum["M<-20.55"]["galaxies"], G),
        it("SDSS, M < −21", "SDSS, M < −21", lum["M<-21.0"]["galaxies"], G),
        it("SDSS, M < −21,5", "SDSS, M < −21.5", lum["M<-21.5"]["galaxies"], G),
        it("SDSS, M < −22", "SDSS, M < −22", lum["M<-22.0"]["galaxies"], G),
        it("без пар ближе 3′", "no pairs < 3′", lum["M<-20.55_drop180arcsec"]["galaxies"], T, "square"),
        it("Tempel, как есть", "Tempel, as observed", gp["runs"]["all_dist"], T, "square"),
        it("Tempel, без пальцев Бога", "Tempel, no FoG", gp["runs"]["all_distcor"], T, "square"),
        mock("логн. мок, реальное", "lognormal, real space", "b1.2_real"),
        mock("логн. мок, z-простр.", "lognormal, z-space", "b1.2_kaiser"),
        mock("логн. мок, + пальцы Бога", "lognormal, + FoG", "b1.2_kaiser_fog300"),
        nbody("N-body мок, реальное", "N-body mock, real space", ump["excess"]["obs_sm_real"], um["runs"]["obs_sm_real"]["cells"]),
        nbody("N-body мок, z-простр.", "N-body mock, z-space", ump["zspace_mean"], um["runs"]["obs_sm_zspace_x"]["cells"]),  # три оси — один мок
        it("модель: кластеры", "model: clusters", rb["toy"]["thomas_mu5_s0.004"], M, "diamond", True, "vs_poisson"),
        it("модель: нити", "model: filaments", rb["toy"]["voronoi_web"], M, "diamond", True, "vs_poisson"),
        it("модель: отталкивание", "model: repulsion", rb["toy"]["rsa_phi0.30"], R, "diamond", False, "vs_poisson"),
    ]
    return {"web_sym": {"type": "dots", "items": items, "ref": 0, "min": -3.5, "max": 5, "dec": 1, "labelW": 210,
                        "vhead": L("избыток, п.п.", "excess, pp"), "unit": L("ячеек", "cells"),
                        "x": {"label": L("избыток доли симметричных ячеек над случайными точками при том же числе граней, процентные пункты",
                                         "excess share of symmetric cells over random points at the same number of faces, percentage points")},
                        "tip": L("{name}: {v} ± {e} п.п. ({n} ячеек)", "{name}: {v} ± {e} pp ({n} cells)")}}  # FoG = fingers of God


def main():
    charts = {}
    charts.update(dust())
    charts.update(kepler())
    charts.update(gaia())
    charts.update(cosmic())
    (SITE / "data").mkdir(exist_ok=True)
    json.dump(charts, open(SITE / "data" / "charts.json", "w"), ensure_ascii=False, separators=(",", ":"))
    (SITE / "img").mkdir(exist_ok=True)
    for dst, src in IMAGES.items():
        if src.exists():
            shutil.copy2(src, SITE / "img" / dst)
        else:
            print("missing", src)
    print({k: (len(v.get("series", v.get("items", []))) if isinstance(v, dict) else 0) for k, v in charts.items()})


if __name__ == "__main__":
    main()
