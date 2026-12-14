"""Bondi-nugget hypothesis, part 4a: direct structure models of heavy nuggets (instead of extrapolating the emulator).

Uses scripts/nugget_structure.py (equations of Cabral+2026, analytic opacity branch). Grid: mirror-core density
rho_core = 0.01-100 rho_sun, nugget mass 1e22-1e28 g, luminosity 1e-4 - 1 L_sun (xi chosen so that L_heating = L).
For each model: T_eff, R, central temperature and density of the nugget, optical depth, and the same T_eff from the
emulator of script 41. Models with T_eff < 5000 K need the Freedman opacity table we do not have and are flagged.
Outputs: data/heavy_nuggets.csv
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

if __name__ == "__main__":
    em._bb = em._load_bb()
    c, _ = em.fit_emulator()
    rows = []
    t0 = time.time()
    for rho in [0.01, 0.1, 1.0, 10.0, 100.0]:
        for lm in [22, 23, 24, 25, 26, 27, 28]:
            for ll in [-4, -3, -2, -1, 0]:
                M = 10.0**lm / 1e3
                xi = 10.0**ll * LSUN_W / (ns.X / ns.MH * rho * M)
                o = ns.model(xi, rho, M)
                T_em = 10 ** (em.feats(lm, ll, np.log10(rho)) @ c)[0]
                r = dict(rho_core=rho, logM=lm, logL=ll, xi=xi, T_em=T_em)
                if o is not None:
                    r.update(T=o["Teff"], R_Rsun=o["R"] / 6.957e8, T_minus=o["Teff_minus"], Tc=o["T_c"], rho_c=o["rho_c"],
                             tau_c=o["tau_c"], mismatch=o["mismatch"], M_over_core=o["M"] / o["m_ms_R"],
                             logg=np.log10(o["g"] * 100))
                rows.append(r)
        print(f"rho_core {rho}: {time.time() - t0:.0f} s", flush=True)
    D = pd.DataFrame(rows)
    D["dlogT"] = np.log10(D["T"] / D.T_em)
    D.to_csv("data/heavy_nuggets.csv", index=False)
    pd.set_option("display.width", 250)
    print(D[["rho_core", "logM", "logL", "T", "T_minus", "T_em", "dlogT", "R_Rsun", "Tc", "rho_c", "M_over_core", "logg"]]
          .to_string(float_format=lambda x: f"{x:.3g}"))
    h = D[D["T"] > 5000]
    print(f"\nhot models (T_eff > 5000 K): n = {len(h)} of {len(D)} (failed: {D['T'].isna().sum()})")
    print("log10(T_direct / T_emulator): median %.3f, rms %.3f, max |.| %.3f" % (h.dlogT.median(), h.dlogT.std(), h.dlogT.abs().max()))
    print(h.groupby("rho_core").dlogT.agg(["median", "std", "min", "max"]).round(3).to_string())
    print("extrapolated part only (masses above the published grid per rho_core):")
    gmax = {0.01: 29.7, 0.1: 28.4, 1.0: 26.4, 10.0: 24.3, 100.0: 22.8}
    e = h[h.logM > h.rho_core.map(gmax)]
    print(e.groupby("rho_core").dlogT.agg(["count", "median", "std", "min", "max"]).round(3).to_string())
    print("max nugget central temperature: %.3g K" % D.Tc.max())
