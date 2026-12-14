"""Bondi-nugget hypothesis, part 9: a population of mirror stars of different masses instead of 1 M_sun only.

What changes with the mirror-star mass m (all from the same assumptions as script 36):
 * accretion: BHL rate ~ m^2 (scripts 40 rates; ballistic WNM ~ m), no H II feedback (<= 0.1 dex for the disk);
 * core: central density and temperature of an ordinary main-sequence star of that mass at 10 Gyr (Chabrier & Baraffe
   1997, table in script 36; 1 M_sun = present Sun), core composition X = 0.70 (m <= 0.8, unburnt) or 0.35 (1 M_sun);
 * heating: L_heat = 0.45 eps^2 (1.5e7 K / T_core)^(1/2) (rho_core/rho_sun) X M_nug / m_H (Armstrong+2023 Eq. 5);
 * saturation: "thermostat" L <= L_MS(m) (the star's own luminosity: m^4 above 0.43 M_sun, 0.23 m^2.3 below), and
   "conduction+e" additionally L <= L_cond(R) with radiative + electron conductivity at the star's T_core, rho_core
   (script 44 formulas);
 * nugget structure: thick-nugget emulator (depends on the mirror-core density only) + direct-model correction.
Population: Chabrier (2003) lognormal single-star IMF, 0.1-1 M_sun, 10 bins (script 36), <M> = 0.311 M_sun.
Limit: each mass bin alone, f_i = f_max(bin, CL 99.5%, star mass <M>) / w_i (Bonferroni over 10 bins), f_pop = min f_i.
Reference: all mirror stars 1 M_sun (scripts 44 and 47, which use rho_core as a free parameter instead).
Single-threaded, low priority. Outputs: data/bondi_mass_function.csv, data/bondi_mass_function.log
"""
import importlib
import os
import sys

os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, "scripts")
import counts  # noqa: E402

em = importlib.import_module("41_bondi_emulator")
sat = importlib.import_module("44_saturation")
b40 = importlib.import_module("40_bondi_nuggets")
mf = importlib.import_module("36_mass_function")

RHO_SUN = 150.0
EPS = np.logspace(-14, -8, 25)
TAU = 10.0


def l_ms(m):
    return m**4 if m > 0.43 else 0.23 * m**2.3


def mdot(m, kin):
    u, duty = b40.KIN[kin]
    tot = 0.0
    for ph, (n, Tg, ff, mu, fluid) in b40.PHASES.items():
        tot += ff * (b40.mdot_bhl(m, n, Tg, mu, u) if fluid else b40.mdot_ballistic(m, n, u))
    return duty * tot


def l_cond(R_cm, rho_f, T, X, sink=1 / 3):
    kap = 0.34 + 0.86 * rho_f
    k_rad = 4 * sat.A_RAD * sat.CL * T**3 / (3 * kap * rho_f * RHO_SUN)
    return 4 * np.pi / 5 * sink * R_cm * (k_rad + sat.K_e(rho_f, X, T)) * T / sat.LSUN


def lum(c, dcorr, logM, Lh, rho, T, X, cap, bracket):
    L = min(Lh, cap)
    if bracket == "thermostat":
        return L
    for _ in range(60):
        _, R = sat.TR(c, logM, L, rho, dcorr)
        Ln = min(Lh, cap, l_cond(R, rho, T, X))
        if abs(np.log(Ln / L)) < 1e-4:
            break
        L = np.sqrt(L * Ln)
    return L


def main():
    em._bb = em._load_bb()
    c, _ = em.fit_emulator()
    dcorr = sat.correction()
    m, w, mmean = mf.chabrier_bins()
    print(f"<M> = {mmean:.3f} Msun")
    print("  m     w      rho_core/rho_sun  T_core     X     L_MS      lg M_nug disk / halo (10 Gyr)")
    bins = []
    for mi, wi in zip(m, w):
        lT, lr = mf.CB97[mi][10]
        rho, T = 10**lr / RHO_SUN, 10**lT
        X = 0.35 if mi >= 1.0 else 0.70
        lMd = np.log10(mdot(mi, "disk") * TAU * 1e9 * 3.156e7)
        lMh = np.log10(mdot(mi, "halo") * TAU * 1e9 * 3.156e7)
        bins.append((mi, wi, rho, T, X, l_ms(mi), {"disk": lMd, "halo": lMh}))
        print(f"  {mi:.2f}  {wi:.3f}  {rho:8.2f}  {T:9.3g}  {X:.2f}  {l_ms(mi):8.2e}  {lMd:.2f} / {lMh:.2f}")
    rows = []
    for kin in ["disk", "halo"]:
        for eps in EPS:
            for br in ["thermostat", "conduction+e"]:
                fi = []
                for mi, wi, rho, T, X, cap, lM in bins:
                    logM = lM[kin]
                    Lh = 0.45 * eps**2 * np.sqrt(1.5e7 / T) * rho * X * (10**logM / 1e3) / sat.MH_KG / (sat.LSUN / 1e7)
                    L = lum(c, dcorr, logM, Lh, rho, T, X, cap, br)
                    if L < 1e-11:
                        fi.append(np.inf)
                        rows.append(dict(kin=kin, eps=eps, bracket=br, m=mi, w=wi, logM=logM, L=L, MG=np.nan, BR=np.nan, f_bin=np.inf))
                        continue
                    Te, R = sat.TR(c, logM, L, rho, dcorr)
                    MG, BR = em._bb(Te, R / 100)
                    f = counts.f_max(MG, BR, cl=1 - 0.05 / len(bins), m_ms=mmean)[0] / wi
                    fi.append(f)
                    rows.append(dict(kin=kin, eps=eps, bracket=br, m=mi, w=wi, logM=logM, L=L, T=Te, MG=MG, BR=BR, f_bin=f))
            print(f"{kin} done", flush=True) if eps == EPS[-1] else None
    D = pd.DataFrame(rows)
    D.to_csv("data/bondi_mass_function.csv", index=False)
    return D


def summary(D):
    pd.set_option("display.width", 250)
    P = D.groupby(["kin", "bracket", "eps"]).f_bin.min().rename("f_pop").reset_index()
    best = D.loc[D.groupby(["kin", "bracket", "eps"]).f_bin.idxmin()][["kin", "bracket", "eps", "m"]]
    P = P.merge(best, on=["kin", "bracket", "eps"])
    print("\npopulation limit f_pop (best mass bin, Bonferroni) and the bin that gives it:")
    for (kin, br), g in P.groupby(["kin", "bracket"]):
        print(f"\n{kin}, {br}:")
        print("  " + "  ".join(f"{e:.0e}: {f:.1e} ({mm:.2f})" for e, f, mm in zip(g.eps, g.f_pop, g.m) if e <= 1.01e-9))
        ok = (g.sort_values("eps").f_pop < 1).values
        i = len(ok)
        while i > 0 and ok[i - 1]:
            i -= 1
        e = g.sort_values("eps").eps.values
        print(f"  smallest eps with f_pop < 1 for all larger eps: {e[i]:.0e}" if i < len(ok) else "  nowhere")
    print("\nper-bin luminosity and M_G at eps = 1e-10 (disk):")
    g = D[(D.kin == "disk") & np.isclose(np.log10(D.eps), -10, atol=0.01)]
    print(g.pivot(index="m", columns="bracket", values="L").to_string(float_format=lambda x: f"{x:.2e}"))
    print(g.pivot(index="m", columns="bracket", values="MG").to_string(float_format=lambda x: f"{x:.1f}"))


if __name__ == "__main__":
    summary(main())
