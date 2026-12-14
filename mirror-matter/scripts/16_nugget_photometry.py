"""Independent Gaia synthetic photometry and H-alpha equivalent widths for optically thin nugget models
(Armstrong et al. 2023; Cloudy .con outputs from github.com/davidrcurtin/mirror_star_emissions).

Photometry follows Riello et al. (2021) as quoted by the authors: place the source at 10 pc,
N_b = (P_A / hc) * Int F_lambda T_b(lambda) lambda dlambda,  m_b = -2.5 log10 N_b + ZP_b,
P_A = 0.7278 m^2, EDR3 Vega ZP: G 25.6874, BP 25.3385, RP 24.7479. Passbands: Gaia EDR3 (SVO copies).
Check: a 5772 K blackbody with L = L_sun should give roughly the Sun's M_G = 4.67, BP-RP = 0.82.

EW(Halpha+[NII]) is computed from Cloudy's line columns (reflin + outlin) over 650-663 nm, against
the pure continuum (total - lines) averaged over the same window: the quantity the XP index measures.
"""
import glob, os, re, sys
import numpy as np, pandas as pd

H, C = 6.62607015e-34, 2.99792458e8
PA = 0.7278
ZP = {"G": 25.6874, "Gbp": 25.3385, "Grp": 24.7479}
PC = 3.0857e16  # m
LSUN = 3.828e26  # W

def band(b):
    d = np.loadtxt(f"data/gaia_passbands/GAIA3_{b}.dat")
    return d[:, 0] / 10.0, d[:, 1]  # nm, transmissivity

BANDS = {b: band(b) for b in ZP}

def mags(lam_nm, Llam_W_per_nm, dist_m=10 * PC):
    f = Llam_W_per_nm / (4 * np.pi * dist_m**2)  # W m^-2 nm^-1
    out = {}
    for b, (wl, T) in BANDS.items():
        fi = np.interp(wl, lam_nm, f, left=0, right=0)
        N = PA / (H * C) * np.trapezoid(fi * T * wl * 1e-9, wl)
        out[b] = -2.5 * np.log10(N) + ZP[b]
    return out["G"], out["Gbp"] - out["Grp"]

def blackbody_check(T=5772.0):
    lam = np.linspace(200, 1200, 4000)  # nm
    lm = lam * 1e-9
    B = 2 * H * C**2 / lm**5 / (np.exp(H * C / (lm * 1.380649e-23 * T)) - 1)  # W m^-3 sr^-1
    Llam = B * np.pi * 1e-9  # per nm, per unit area
    Llam *= LSUN / np.trapezoid(Llam, lam)  # normalise to L_sun
    return mags(lam, Llam)

def read_con(path):
    d = pd.read_csv(path, sep="\t", comment=None, header=0, usecols=range(9), engine="python")
    d.columns = ["lam_um", "incident", "trans", "diffout", "nettrans", "reflc", "total", "reflin", "outlin"]
    d = d.apply(pd.to_numeric, errors="coerce").dropna()
    lam_nm = d.lam_um.values * 1000.0
    o = np.argsort(lam_nm); lam_nm = lam_nm[o]
    nuLnu_tot = d.total.values[o] * 1e-7  # erg/s -> W
    nuLnu_line = (d.reflin.values + d.outlin.values)[o] * 1e-7
    Llam_tot = nuLnu_tot / lam_nm  # W/nm  (nu L_nu = lambda L_lambda)
    Llam_line = nuLnu_line / lam_nm
    return lam_nm, Llam_tot, Llam_line

def ew_window(lam, Ltot, Lline, lo=650.0, hi=663.0):
    w = (lam >= lo) & (lam <= hi)
    cont = Ltot[w] - Lline[w]
    line_flux = np.trapezoid(Lline[w], lam[w])
    return line_flux / max(np.mean(cont), 1e-300)  # nm

if __name__ == "__main__":
    g, c = blackbody_check()
    print(f"check: 5772 K blackbody, L_sun -> M_G = {g:.2f}, BP-RP = {c:.2f}  (Sun: 4.67, 0.82)")
    props = pd.read_csv("data/models/thin/1PlottedNuggetProperties.csv"); props.columns = [x.strip('#"') for x in props.columns]
    pick = pd.read_csv("data/models/thin/con_pick_1RhoDM.csv")
    rows = []
    for _, r in pick.iterrows():
        lam, Lt, Ll = read_con(f"data/models/thin/con/{r['name']}")
        G, BR = mags(lam, Lt)
        Lbol = np.trapezoid(Lt, lam) / LSUN  # only the tabulated range; a check of the table's L
        ew = ew_window(lam, Lt, Ll)
        tab = props.loc[r.row]
        rows.append(dict(name=r["name"], logL_tab=tab.Lumi, MG_tab=tab.G, BR_tab=tab["Gbp-Grp"],
                         MG_mine=G, BR_mine=BR, ew_Ha_NII_nm=ew, logXi=tab.Xi, logMass=tab.Mass, logT=tab.Temp))
    out = pd.DataFrame(rows)
    out["dMG"] = out.MG_mine - out.MG_tab; out["dBR"] = out.BR_mine - out.BR_tab
    out.to_csv("data/models/thin/nugget_photometry_check_1RhoDM.csv", index=False)
    pd.set_option("display.width", 200)
    print(out[["logL_tab", "MG_tab", "MG_mine", "dMG", "BR_tab", "BR_mine", "dBR", "ew_Ha_NII_nm"]].round(2).to_string())
    print("\nmedian dMG = %.3f, median dBR = %.3f" % (out.dMG.median(), out.dBR.median()))
