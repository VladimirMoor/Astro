"""Observing plan for the spectroscopy targets (13 sub-WD objects whose PS1 colours cannot separate
"white dwarf" from "optically thin nugget", plus the PS1 outlier).

Requirement (see REPORT, section 17): R ~ 1000-2000, 3800-7000 A, S/N >= 20 per A at H-alpha. That detects
the narrow H-alpha+[NII] emission of the nearest thin-nugget models (EW 4-17 A) at > 10 sigma, separates
DA (broad Balmer absorption) from DC (featureless), and shows Mg b / Na D / narrow Balmer lines of a
low-gravity (log g ~ 4) thick-nugget photosphere.

Exposure times: simple background-limited estimate at 6500 A,
  S = F * A * eff * t,  B = sky(20.8 AB/arcsec^2, dark) * Omega * A * eff * t,  S/N = S / sqrt(S + B),
F from the PS1 r magnitude (AB), Omega = 1" slit x 2" extraction = 2 arcsec^2 (seeing ~1"),
eff = total throughput incl. atmosphere and slit losses. Rough: the plan uses t_plan = 2 t + 10 min (margin for seeing/slit losses and moonlight, plus acquisition
of faint high-proper-motion targets). Use the facility ETC for an actual proposal.
Coordinates are propagated to epoch 2027.0 with Gaia DR4 proper motions (ref. epoch 2017.5).
Best months: the target transits near local midnight.

Output: data/spectroscopy_plan.csv
"""
import numpy as np
import pandas as pd

T = pd.read_csv("data/spectroscopy_targets.csv")

TEL = {  # name: (effective collecting area m^2, total throughput)
    "10 m (GTC/OSIRIS+, Keck/LRIS)": (73.0, 0.20),
    "8 m (VLT/FORS2, Gemini/GMOS)": (50.0, 0.20),
    "6 m (BTA/SCORPIO-2)": (24.0, 0.15),
    "4 m (WHT/ISIS, SOAR/Goodman)": (12.0, 0.20),
}
SN, LAM, SKY, OMEGA = 20.0, 6500.0, 20.8, 2.0
H_ERG, C_A = 6.626e-27, 2.998e18


def photons_per_s_A(m_ab):
    fnu = 3631e-23 * 10 ** (-0.4 * m_ab)
    flam = fnu * C_A / LAM**2
    return flam / (H_ERG * C_A / LAM)  # ph / s / cm^2 / A


def t_exp(m_ab, area_m2, eff):
    s = photons_per_s_A(m_ab) * area_m2 * 1e4 * eff
    b = photons_per_s_A(SKY) * OMEGA * area_m2 * 1e4 * eff
    # SN^2 = (s t)^2 / ((s + b) t)  ->  t = SN^2 (s + b) / s^2
    return SN**2 * (s + b) / s**2


def months(ra_deg):
    # RA transiting at local midnight: ~ 0h late Sep, 6h late Dec, 12h late Mar, 18h late Jun
    names = ["янв", "фев", "мар", "апр", "май", "июн", "июл", "авг", "сен", "окт", "ноя", "дек"]
    m = int(round(8.75 + ra_deg / 30.0)) % 12  # 0 = Jan
    return "–".join(names[(m + k) % 12] for k in (-1, 1))


def main():
    from astropy.table import Table
    tg = set(np.asarray(Table.read("data/sdss_dr20_targets.fits")["gaia_dr3_source_id"]).astype(np.int64))
    rows = []
    for _, r in T.iterrows():
        dt = 2027.0 - 2017.5
        dec = r.dec + r.pmdec * dt / 3.6e6
        ra = r.ra + r.pmra * dt / 3.6e6 / np.cos(np.radians(r.dec))
        mr = r.r if np.isfinite(r.r) else r.phot_g_mean_mag
        row = dict(gaia_dr3=r.dr3, ra_2027=round(ra, 6), dec_2027=round(dec, 6),
                   pm_mas_yr=round(np.hypot(r.pmra, r.pmdec), 1), dist_pc=round(r.dist_pc, 1),
                   G=round(r.phot_g_mean_mag, 2), r_ps1=round(mr, 2), bp_rp=round(r.bp_rp, 2), M_G=round(r.MG, 2),
                   status=r.status, sdss_v_target=int(r.dr3) in tg, best_months=months(ra))
        for k, (a, e) in TEL.items():
            row["t_min " + k.split(" (")[0]] = round(2 * t_exp(mr, a, e) / 60 + 10, 0)
        rows.append(row)
    P = pd.DataFrame(rows)
    P["priority"] = np.where(P.status == "outlier", 1, np.where(~P.sdss_v_target, 2, 3))
    P = P.sort_values(["priority", "G"]).reset_index(drop=True)
    P.to_csv("data/spectroscopy_plan.csv", index=False)
    pd.set_option("display.width", 250)
    print(P.to_string())
    for c in [c for c in P.columns if c.startswith("t_min")]:
        tot = P[c].sum() / 60
        print(f"{c}: total {tot:.1f} h incl. margin and acquisition (all 13); priority 1-2 only: {P[P.priority < 3][c].sum() / 60:.1f} h")


if __name__ == "__main__":
    main()
