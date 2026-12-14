"""Optically thick nuggets (Cabral, Williamson, Curtin, Matzner 2026, arXiv:2604.00106; contour_dict.json from
github.com/davidrcurtin/mirror_star_emissions): recompute Gaia M_G and BP-RP.

The authors' HR placement (em_signatures/make_plots.py) uses M_G = 4.83 - 2.5 log10(L/L_sun), i.e. a bolometric
magnitude with no bolometric correction, and BP-RP from inverting log Teff = 3.999 - 0.654C + 0.709C^2 - 0.316C^3,
an empirical FGK relation, applied down to T_photo ~ 100 K and up to ~4e5 K.
Here the photosphere is a blackbody of radius R_photo and temperature T_photo (L = 4 pi R^2 sigma T^4 holds exactly
in the file), put through the Gaia EDR3 passbands with the same synthetic photometry as script 16.
A blackbody is crude for cool molecular atmospheres, but it gets the optical flux of a 300 K photosphere right
to within orders of magnitude, which the bolometric magnitude does not."""
import json, sys, numpy as np, pandas as pd
sys.path.insert(0, "scripts")
ph = __import__("16_nugget_photometry")
H, C, KB, SIG, LSUN = 6.62607015e-34, 2.99792458e8, 1.380649e-23, 5.670374419e-8, 3.828e26
LAM = np.linspace(300, 1150, 1700)  # nm, covers all three passbands

def bb_mags(T, R_m):
    lm = LAM * 1e-9
    x = np.minimum(H * C / (lm * KB * T), 700)
    B = 2 * H * C**2 / lm**5 / np.expm1(x)          # W m^-3 sr^-1
    Llam = 4 * np.pi * R_m**2 * np.pi * B * 1e-9    # W / nm
    if not np.any(Llam > 0): return np.inf, np.nan
    with np.errstate(divide="ignore"):
        return ph.mags(LAM, Llam)

def points():
    raw = json.load(open("data/models/thick/contour_dict.json")); rows = []
    for k, contours in raw.items():
        for c in contours:
            c = [np.array(a) for a in c]
            ok = (10 ** c[12] > 10)                                # tau_center > 10, as the authors
            lumi = c[3] - np.log10(LSUN); ok &= (lumi > -12) & (lumi < 0)   # authors plot -9..0; keep down to -12
            for i in np.where(ok)[0]:
                rows.append(dict(rho_core=float(k), xi=c[0][i], logL=lumi[i], R_m=10 ** c[4][i], T=10 ** c[5][i],
                                 logM_g=c[7][i] + 3, logg=c[13][i] + 2, tau_c=c[12][i]))
    return pd.DataFrame(rows)

if __name__ == "__main__":
    d = points()
    d["MG_auth"] = 4.83 - 2.5 * d.logL
    from scipy.optimize import brentq
    def col(T):
        f = lambda Cc: 3.999 - 0.654 * Cc + 0.709 * Cc**2 - 0.316 * Cc**3 - np.log10(T)
        try: return brentq(f, -2, 6)
        except ValueError: return np.nan
    d["BR_auth"] = [col(t) for t in d["T"]]
    m = [bb_mags(t, r) for t, r in zip(d["T"], d.R_m)]
    d["MG_bb"] = [x[0] for x in m]; d["BR_bb"] = [x[1] for x in m]
    d["dMG"] = d.MG_bb - d.MG_auth
    d.to_csv("data/models/thick/thick_photometry.csv", index=False)
    print(len(d), "thick nugget points (tau_c > 10, 1e-12 < L/Lsun < 1)")
    bins = [0, 1000, 2000, 3000, 4000, 5000, 7000, 10000, 20000, 1e6]
    d["Tbin"] = pd.cut(d["T"], bins)
    print(d.groupby("Tbin", observed=True).agg(n=("T", "size"), dMG_med=("dMG", "median"),
          BR_auth=("BR_auth", "median"), BR_bb=("BR_bb", "median")).round(2).to_string())
    vis = d[d.MG_bb < 20 + 5 - 5 * np.log10(10)]   # brighter than G=20 at 10 pc at least
    print("\nG<20 within 100 pc requires M_G<15; points with M_G_bb<15:", int((d.MG_bb < 15).sum()),
          " M_G_auth<15:", int((d.MG_auth < 15).sum()))
