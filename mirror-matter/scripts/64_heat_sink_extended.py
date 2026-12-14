"""Bondi-nugget hypothesis, part 24: the heat-sink star of script 61, three extensions.

1. Back-flow. The published heating ~ rho' T'^(-1/2) assumes the nugget is much colder than the mirror plasma. The
   Coulomb energy exchange between two Maxwellian gases of similar particle mass goes as
   n n' (T' - T_n) / (T' + T_n)^(3/2), which reduces to the published law for T_n << T'. With it, the strength A
   (~ eps^2 m_nugget) that a given sink L_sink needs is A = L_sink (T' + T_n)^(3/2) / (rho' (T' - T_n)), evaluated
   along the model sequences of script 61 for nugget temperatures T_n = 1e5, 3e5, 1e6 K. This tells whether the
   cold-pocket branch survives when the pocket cannot cool below the nugget.
2. A 0.4 Msun star (the mass that dominates the mass-function limits, section 18z), same solver and calibration.
3. Hydrogen burn-out: for selected models the time to exhaust hydrogen where burning is fastest,
   t_X = X Q / eps_nuc,max (Q = 6.4e18 erg/g), and where that place is (centre or a shell around the cold pocket),
   versus the star without a sink. Homogeneous ZAMS composition: a first-order estimate, not an evolution track.
Outputs: data/heat_sink_extended.csv, data/heat_sink_backflow.csv, data/heat_sink_extended.log
"""
import importlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, "scripts")
h = importlib.import_module("61_heat_sink_star")

Q_H = 6.4e18
YR = 3.156e7


def backflow():
    D = pd.read_csv("data/heat_sink_star.csv")
    D = D[D.ok & (D.L_sink > 0)].copy()
    out = []
    for rn, g in D.groupby("r_n"):
        g = g.sort_values("L_sink")
        for Tn in (0.0, 1e5, 3e5, 1e6):
            T = g.Tc.values
            A = np.where(T > Tn, g.L_sink.values * (T + Tn) ** 1.5 / (g.rho_c.values * np.maximum(T - Tn, 1e-30)), np.inf)
            A = A / A[0]
            k = int(np.argmax(np.where(np.isfinite(A), A, -1)))
            fold = k < len(A) - 1
            for ls, a, t in zip(g.L_sink.values, A, T):
                out.append(dict(r_n=rn, T_n=Tn, L_sink=ls, Tc=t, A_rel=a))
            print(f"  r_n {rn:.2f} Rsun, T_n {Tn:.0e} K: A(L_sink)/A(first) = " +
                  ", ".join(("inf" if not np.isfinite(a) else f"{a:.3g}") for a in A) +
                  (f"  -> maximum at L_sink = {g.L_sink.values[k]:.3g} Lsun" if fold else "  -> monotonic"))
    B = pd.DataFrame(out)
    B.to_csv("data/heat_sink_backflow.csv", index=False)


def profile_burn(x, Ls, rn):
    Pc, Tc, R, Lsurf = np.exp(x)
    a = h.from_centre(Pc, Tc, Ls, rn)
    mm = np.linspace(a.t[0], h.MF, 3000)
    r, P, L, T = a.sol(mm)
    b = h.from_surface(R, Lsurf, Ls, rn)
    m2 = np.linspace(h.MF, b.t[0], 3000)
    r2, P2, L2, T2 = b.sol(m2)
    rr = np.r_[r, r2[::-1]]
    PP, TT = np.r_[P, P2[::-1]], np.r_[T, T2[::-1]]
    en = np.array([h.eps_nuc(h.rho_of(p, t), t) for p, t in zip(PP, TT)])
    k = int(np.argmax(en))
    return en[k], rr[k] / h.RSUN


def star(mass, fracs, rns, guess):
    h.M = mass * h.MSUN
    h.MF = 0.5 * h.M
    s = h.solve(0.0, 0.05 * h.RSUN, guess)
    base = h.describe(s.x, 0.0, 0.05 * h.RSUN)
    e0, r0 = profile_burn(s.x, 0.0, 0.05 * h.RSUN)
    t0 = h.X * Q_H / e0 / YR
    print(f"\n{mass} Msun ZAMS, no sink: T_c {base['Tc']:.3e}, rho_c {base['rho_c']:.0f}, R {base['R']:.3f}, L {base['L_surf']:.4f} Lsun, "
          f"T_eff {base['T_eff']:.0f}, convective envelope {base['m_conv_env']:.3f} Msun; central H burn-out time "
          f"{t0:.3g} yr (residual {np.max(np.abs(s.fun)):.1e})", flush=True)
    rows = [dict(base, M_star=mass, eps_max=e0, r_eps_max=r0, t_X=t0, t_X_rel=1.0)]
    for rn in rns:
        x = s.x.copy()
        fails = 0
        for f in fracs:
            if fails >= 2:
                break
            Ls = f * base["L_surf"] * h.LSUN
            t = h.solve(Ls, rn * h.RSUN, np.exp(x))
            err = np.max(np.abs(t.fun))
            if err < 1e-4:
                fails = 0
                x = t.x
                d = h.describe(t.x, Ls, rn * h.RSUN)
                e, re = profile_burn(t.x, Ls, rn * h.RSUN)
                d.update(M_star=mass, eps_max=e, r_eps_max=re, t_X=h.X * Q_H / e / YR, t_X_rel=e0 / e,
                         lifetime_rel=base["L_nuc"] / d["L_nuc"])
                rows.append(d)
                print(f"  r_n {rn:.2f}, L_sink {f:.3g} L0: T_c {d['Tc']:.3e}, rho_c {d['rho_c']:.0f}, R {d['R']:.3f}, "
                      f"L_surf {d['L_surf']:.4f}, L_nuc {d['L_nuc']:.4f}; fastest burning at {re:.3f} Rsun, H gone there in "
                      f"{d['t_X']:.3g} yr ({e0 / e:.2f} of no-sink)", flush=True)
            else:
                fails += 1
                print(f"  r_n {rn:.2f}, L_sink {f:.3g} L0: no converged model (residual {err:.1e})", flush=True)
    return rows


def main():
    print("1. back-flow: heating ~ rho' (T' - T_n) / (T' + T_n)^1.5 along the 1 Msun sequences of script 61")
    backflow()
    print("\n2-3. 0.4 Msun star and hydrogen burn-out")
    rows = star(1.0, [0.1, 0.316, 1.0, 3.16], [0.03, 0.1], np.array([1.4e17, 1.39e7, 0.907 * h.RSUN, 0.737 * h.LSUN]))
    # 0.4 Msun: continuation in mass from the 1 Msun solution
    x = np.log([1.4e17, 1.39e7, 0.907 * h.RSUN, 0.737 * h.LSUN])
    for mass in (0.9, 0.8, 0.7, 0.6, 0.5, 0.45, 0.4):
        h.M = mass * h.MSUN
        h.MF = 0.5 * h.M
        t = h.solve(0.0, 0.05 * h.RSUN, np.exp(x))
        print(f"  continuation {mass} Msun: residual {np.max(np.abs(t.fun)):.1e}, T_c {np.exp(t.x[1]):.3e}, "
              f"R {np.exp(t.x[2]) / h.RSUN:.3f}, L {np.exp(t.x[3]) / h.LSUN:.4f}", flush=True)
        x = t.x
    rows += star(0.4, list(np.logspace(-3, 0.5, 15)), [0.01, 0.03, 0.1], np.exp(x))
    D = pd.DataFrame(rows)
    D.to_csv("data/heat_sink_extended.csv", index=False)


if __name__ == "__main__":
    main()
