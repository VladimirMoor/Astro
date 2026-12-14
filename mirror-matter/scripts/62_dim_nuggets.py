"""Bondi-nugget hypothesis, part 22: dim nuggets (1e-6 - 1e-5 L_sun) directly, and the heating thresholds without
clipping at the grid edge.

In section 18o the threshold nuggets (1e-4 - 1e-6 L_sun) lay below the direct-model grid (L >= 1e-4 L_sun), and K_eff
was taken at its edge. Here:
  1. direct models at logL = -6, -5 for logM 22-28 and all five rho_core, with the Freedman 2014 opacity below 5000 K
     (script 59) - these nuggets are cold (~1000-3000 K at the photosphere);
  2. the cold logL = -4 ... -2 models of script 43 replaced by their Freedman versions (script 59);
  3. T_eff of the direct models compared with the emulator of script 41 (which the f limits use);
  4. K_eff (script 55: ionisation, Pauli blocking, mirror nuclei -> free electrons) on the extended grid and the
     thresholds recomputed with K_eff interpolated at the actual threshold luminosity.
Outputs: data/dim_nuggets.csv, data/dim_nuggets_keff.csv, data/dim_nuggets_thresholds.csv, data/dim_nuggets.log
"""
import importlib
import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.interpolate import LinearNDInterpolator  # noqa: E402

sys.path.insert(0, "scripts")
import nugget_structure as ns  # noqa: E402

em = importlib.import_module("41_bondi_emulator")
s55 = importlib.import_module("55_nugget_ionization")
s59 = importlib.import_module("59_freedman_opacity")
LSUN_W = 3.828e26


def main():
    em._bb = em._load_bb()
    c, _ = em.fit_emulator()
    ns.kappa, ns.kappa_v = s59.kappa, s59.kappa_v
    rows = []
    t0 = time.time()
    for rho in [0.01, 0.1, 1.0, 10.0, 100.0]:
        for lm in [22, 23, 24, 25, 26, 27, 28]:
            for ll in [-6, -5]:
                M = 10.0**lm / 1e3
                xi = 10.0**ll * LSUN_W / (ns.X / ns.MH * rho * M)
                o = ns.model(xi, rho, M)
                T_em = 10 ** (em.feats(lm, ll, np.log10(rho)) @ c)[0]
                r = dict(rho_core=rho, logM=lm, logL=ll, xi=xi, T_em=T_em)
                if o is not None:
                    r.update(T=o["Teff"], R_Rsun=o["R"] / 6.957e8, Tc=o["T_c"], rho_c=o["rho_c"], mismatch=o["mismatch"])
                rows.append(r)
                print(f"  rho {rho:6g} logM {lm} logL {ll}: T direct {r.get('T', np.nan):6.0f} K, emulator {T_em:6.0f} K, "
                      f"T_c {r.get('Tc', np.nan):.3g}, rho_c {r.get('rho_c', np.nan):.3g} [{time.time() - t0:.0f} s]", flush=True)
    N = pd.DataFrame(rows)
    N["source"] = "62 (Freedman)"
    N.to_csv("data/dim_nuggets.csv", index=False)
    ok = N.dropna(subset=["T"])
    d = np.log10(ok["T"] / ok.T_em)
    print(f"\nconverged {len(ok)} of {len(N)}; log10(T_direct / T_emulator): median {d.median():+.3f}, rms "
          f"{np.sqrt((d**2).mean()):.3f}, max |.| {d.abs().max():.3f}")
    print(ok.assign(d=d).groupby("rho_core").d.agg(["median", "min", "max"]).round(3).to_string())

    # combined grid: script 43 (hot) + script 59 (cold, Freedman) + this script (dim)
    H = pd.read_csv("data/heavy_nuggets.csv")
    F = pd.read_csv("data/freedman_nuggets.csv")
    H = H.merge(F[["rho_core", "logM", "logL", "T_fr", "Tc_fr", "rho_c_fr"]], on=["rho_core", "logM", "logL"], how="left")
    cold = H.T_fr.notna()
    H.loc[cold, "T"], H.loc[cold, "Tc"], H.loc[cold, "rho_c"] = H.T_fr[cold], H.Tc_fr[cold], H.rho_c_fr[cold]
    G = pd.concat([H[["rho_core", "logM", "logL", "xi", "T", "Tc", "rho_c"]], ok[["rho_core", "logM", "logL", "xi", "T", "Tc", "rho_c"]]])
    G = G.dropna(subset=["Tc", "rho_c"])
    B = pd.read_csv("data/born_channels.csv")
    K = []
    for _, r in G.iterrows():
        k, xm, Sm = s55.k_eff(r, B)
        K.append(dict(rho_core=r.rho_core, logM=r.logM, logL=r.logL, T_eff=r["T"], Tc=r.Tc, K_eff=k, x_mean=xm))
    D = pd.DataFrame(K)
    D.to_csv("data/dim_nuggets_keff.csv", index=False)
    pd.set_option("display.width", 200)
    print("\nK_eff on the extended grid (rows logM, columns logL):")
    for rc, g in D.groupby("rho_core"):
        print(f"\nrho_core = {rc:g}:")
        print(g.pivot_table(index="logM", columns="logL", values="K_eff").to_string(float_format=lambda v: f"{v:.1f}"))

    # thresholds: f(eps_eff) from data/electron_channels_feff.csv; eps = eps_eff / sqrt(K_eff(M, L(eps_eff)))
    T18 = pd.read_csv("data/nugget_ionization_thresholds.csv")
    out = []
    for _, t in T18.iterrows():
        d = D[D.rho_core == t.rho_core].dropna(subset=["K_eff"])
        f = LinearNDInterpolator(np.c_[d.logM, d.logL], d.K_eff)
        lm = np.clip(t.logM, d.logM.min(), d.logM.max())
        ll = t.logL_at_threshold
        inside = d.logL.min() <= ll <= d.logL.max()
        k = float(f(lm, np.clip(ll, d.logL.min(), d.logL.max())))
        out.append(dict(rho_core=t.rho_core, kin=t.kin, logL_at_threshold=ll, inside_grid=inside, K_eff_18o=t.K_eff,
                        K_eff=k, published=t.published, threshold_18o=t.ionised, threshold=t.published / np.sqrt(k)))
    O = pd.DataFrame(out)
    O.to_csv("data/dim_nuggets_thresholds.csv", index=False)
    print("\nthresholds with K_eff at the actual threshold luminosity (no clipping):")
    print(O.to_string(index=False, float_format=lambda v: f"{v:.3g}"))


if __name__ == "__main__":
    main()
