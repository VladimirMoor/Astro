"""Bondi-nugget hypothesis, part 19: cold nuggets (T_eff < 5000 K) with the Freedman et al. 2014 molecular opacities.

Freedman, Lustig-Yaeger, Fortney et al. 2014, ApJS 214, 25 (arXiv:1409.0026), Eqs. 3-5 and Table 2: analytic fit to
their Rosseland mean gas opacity (75-4000 K, 1 microbar - 300 bar, solar [M/H] = 0), kappa = kappa_lowP + kappa_highP
[cm^2/g], P in dyn/cm^2. Accuracy: within a factor 2 of their tables for 90% of points.
Used in the nugget solver (scripts/nugget_structure.py) as follows:
  T <= 4000 K: Freedman (P clipped to the fit range);
  4000-5000 K: log-linear blend with the analytic branch;
  T >= 5000 K: analytic branch, unchanged.
The models of data/heavy_nuggets.csv with T_eff < 5000 K are recomputed; T_eff and R are compared with the
analytic-opacity run and with the emulator of script 41 (built on the authors' grid, which does include Freedman).
Outputs: data/freedman_nuggets.csv, data/freedman_nuggets.log
"""
import importlib
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, "scripts")
import nugget_structure as ns  # noqa: E402

em = importlib.import_module("41_bondi_emulator")
LSUN_W = 3.828e26
C_ALL = (10.602, 2.882, 6.09e-15, 2.954, -2.526, 0.843, -5.490)
C_LO = (-14.051, 3.055, 0.024, 1.877, -0.445, 0.8321)
C_HI = (82.241, -55.456, 8.754, 0.7048, -0.0414, 0.8321)
_k_an, _kv_an = ns.kappa, ns.kappa_v


def freedman_cgs(T, P_dyn, met=0.0):
    lT = np.log10(np.clip(T, 75.0, 4000.0))
    lP = np.log10(np.clip(P_dyn, 1.0, 3e8))
    c1, c2, c3, c4, c5, c6, c7 = C_ALL
    low = c1 * np.arctan(lT - c2) - c3 / (lP + c4) * np.exp((lT - c5) ** 2) + c6 * met + c7
    c = np.where(np.asarray(T) < 800.0, 0, 1)
    c8, c9, c10, c11, c12, c13 = [np.where(c == 0, a, b) for a, b in zip(C_LO, C_HI)]
    high = c8 + c9 * lT + c10 * lT**2 + lP * (c11 + c12 * lT) + c13 * met * (0.5 + np.arctan((lT - 2.5) / 0.2) / np.pi)
    return 10**low + 10**high


def kappa_v(T, rho):
    T = np.asarray(T, float)
    rho = np.asarray(rho, float)
    an = _kv_an(T, rho)
    P_dyn = rho * ns.KB * T / ns.MMM * 10.0  # gas pressure, Pa -> dyn/cm^2 (MMM: ionised mu; neutral gas differs by 2x)
    fr = freedman_cgs(T, P_dyn) * 0.1  # cm^2/g -> m^2/kg (electron scattering is negligible when cold)
    w = np.clip((np.log10(np.maximum(T, 1.0)) - np.log10(4000.0)) / (np.log10(5000.0) - np.log10(4000.0)), 0.0, 1.0)
    return np.exp((1 - w) * np.log(fr) + w * np.log(np.maximum(an, 1e-300)))


def kappa(T, rho):
    return float(kappa_v(np.array([T]), np.array([rho]))[0])


def main():
    print("Freedman fit check (T, P[bar] -> kappa cm^2/g): " + "; ".join(
        f"{T:.0f} K, {P:g} bar: {freedman_cgs(T, P * 1e6):.3g}" for T, P in ((300, 1), (1000, 1), (2000, 1e-3), (2000, 1),
                                                                             (3000, 1), (4000, 1e-3), (4000, 1))))
    em._bb = em._load_bb()
    cf, _ = em.fit_emulator()
    H = pd.read_csv("data/heavy_nuggets.csv")
    cold = H[H["T"] < 5000].copy()
    ns.kappa, ns.kappa_v = kappa, kappa_v
    rows = []
    t0 = time.time()
    for i, r in cold.iterrows():
        M = 10.0**r.logM / 1e3
        o = ns.model(r.xi, r.rho_core, M)
        d = dict(rho_core=r.rho_core, logM=r.logM, logL=r.logL, T_an=r["T"], R_an=r.R_Rsun, T_em=r.T_em)
        if o is not None:
            d.update(T_fr=o["Teff"], R_fr=o["R"] / 6.957e8, Tc_fr=o["T_c"], rho_c_fr=o["rho_c"], mismatch=o["mismatch"])
        rows.append(d)
        print(f"  rho {r.rho_core:5g} logM {r.logM:.0f} logL {r.logL:.0f}: T analytic {r['T']:.0f} -> Freedman "
              f"{d.get('T_fr', np.nan):.0f} K (emulator {r.T_em:.0f}); R {r.R_Rsun:.4f} -> {d.get('R_fr', np.nan):.4f} Rsun "
              f"[{time.time() - t0:.0f} s]", flush=True)
    D = pd.DataFrame(rows)
    D["dlogT_fr_an"] = np.log10(D.T_fr / D.T_an)
    D["dlogT_an_em"] = np.log10(D.T_an / D.T_em)
    D["dlogT_fr_em"] = np.log10(D.T_fr / D.T_em)
    D.to_csv("data/freedman_nuggets.csv", index=False)
    ok = D.dropna(subset=["T_fr"])
    print(f"\nconverged {len(ok)} of {len(D)}")
    print("log10 T ratios (median / rms / min / max):")
    for c in ("dlogT_fr_an", "dlogT_an_em", "dlogT_fr_em"):
        v = ok[c]
        print(f"  {c}: {v.median():+.3f} / {np.sqrt((v**2).mean()):.3f} / {v.min():+.3f} / {v.max():+.3f}")
    print(ok.groupby("rho_core")[["dlogT_fr_an", "dlogT_an_em", "dlogT_fr_em"]].median().round(3).to_string())


if __name__ == "__main__":
    main()
