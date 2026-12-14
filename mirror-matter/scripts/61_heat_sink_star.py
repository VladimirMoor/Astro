"""Bondi-nugget hypothesis, part 21: a mirror main-sequence star with a central heat sink (the nugget), own solver.

MESA is not used (multi-GB install, heavy CPU); instead a textbook ZAMS solver: shooting from the centre and from the
photosphere to a fitting point at m = 0.5 M, four unknowns (P_c, T_c, R, L_surface) found with a Newton-type root
solver. A mirror star has the physics of an ordinary one, so the solver is ordinary.
Physics (cgs): homogeneous X = 0.70, Z = 0.02; ideal gas + radiation; opacity = H- (Z-scaled) in series with
(Kramers bf / t + ff + electron scattering), guillotine factor t = 10 calibrated on the solar ZAMS (L, R, T_c within 5%); pp and CNO rates (Kippenhahn & Weigert forms); nabla = min(nabla_rad,
nabla_ad); photosphere T = T_eff, P = 2/3 g / kappa.
Sink: the nugget (radius r_n) removes L_sink from the mirror core: dL/dm = eps_nuc - L_sink g(m), g(m) = exp(-m/m_n)/m_n,
m_n = 4/3 pi r_n^3 rho_c. The heat flows inward to it (L < 0 near the centre: a temperature inversion).
Questions: (1) how the star rebuilds itself (T_c, rho_c, R, L_surface, L_nuc, lifetime ~ 1/L_nuc);
(2) the feedback: the nugget's heating is L_sink = A rho_c T_c^(-1/2) with A ~ eps^2 m_nugget (sections 18-18o), so a
steady state exists for a given A only where A(L_sink) = L_sink sqrt(T_c) / rho_c is reached; if A(L_sink) has a maximum,
stronger nuggets have no steady state (runaway cooling of the core).
Outputs: data/heat_sink_star.csv, data/heat_sink_star.log
"""
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import root

G, A_RAD, C, KB, MH, SIG = 6.674e-8, 7.5657e-15, 2.99792458e10, 1.380649e-16, 1.6726e-24, 5.6704e-5
MSUN, RSUN, LSUN = 1.989e33, 6.957e10, 3.828e33
X, Z = 0.70, 0.02
Y = 1 - X - Z
MU = 1 / (2 * X + 0.75 * Y + 0.5 * Z)
M = 1.0 * MSUN
MF = 0.5 * M
T_GUILL = 10.0  # bound-free guillotine factor, calibrated: ZAMS 1 Msun -> L 0.74 Lsun, R 0.91 Rsun, T_c 1.39e7 K


def rho_of(P, T):
    return max(P - A_RAD * T**4 / 3, 1e-30 * P) * MU * MH / (KB * T)


def kappa(rho, T):
    k_es = 0.2 * (1 + X)
    k_k = (4.34e25 * Z * (1 + X) / T_GUILL + 3.68e22 * (1 - Z) * (1 + X)) * rho * T**-3.5
    k_hm = 2.5e-31 * (Z / 0.02) * np.sqrt(rho) * T**9
    return 1 / (1 / max(k_hm, 1e-30) + 1 / (k_es + k_k))


def eps_nuc(rho, T):
    t6 = T / 1e6
    g11 = 1 + 0.0123 * t6 ** (1 / 3) + 0.0109 * t6 ** (2 / 3) + 0.0009 * t6
    pp = 2.38e6 * g11 * rho * X**2 * t6 ** (-2 / 3) * np.exp(-33.80 * t6 ** (-1 / 3))
    cno = 8.67e27 * rho * X * 0.7 * Z * t6 ** (-2 / 3) * np.exp(-152.28 * t6 ** (-1 / 3))
    return pp + cno


def nabla_ad(P, T):
    beta = (P - A_RAD * T**4 / 3) / P
    term = (1 - beta) * (4 + beta) / beta**2
    return (1 + term) / (2.5 + 4 * term)


NCALL = [0]
NMAX = 200000


def rhs(m, y, Ls, mn):
    NCALL[0] += 1
    if NCALL[0] > NMAX:
        raise ValueError("integration too long")
    r, P, L, T = y
    rho = rho_of(P, T)
    nr = 3 * kappa(rho, T) * L * P / (16 * np.pi * A_RAD * C * G * max(m, 1e-10 * M) * T**4)
    nab = min(nr, nabla_ad(P, T))
    sink = Ls * np.exp(-m / mn) / mn if Ls > 0 else 0.0
    return [1 / (4 * np.pi * r**2 * rho), -G * m / (4 * np.pi * r**4), eps_nuc(rho, T) - sink,
            -G * m * T * nab / (4 * np.pi * r**4 * P)]


def from_centre(Pc, Tc, Ls, rn):
    rhoc = rho_of(Pc, Tc)
    mn = 4 / 3 * np.pi * rn**3 * rhoc if Ls > 0 else 1.0
    m0 = min(1e-6 * M, 0.01 * mn)
    r0 = (3 * m0 / (4 * np.pi * rhoc)) ** (1 / 3)
    P0 = Pc - 3 * G / (8 * np.pi) * (4 * np.pi * rhoc / 3) ** (4 / 3) * m0 ** (2 / 3)
    L0 = eps_nuc(rhoc, Tc) * m0 - Ls * (1 - np.exp(-m0 / mn))
    s = solve_ivp(rhs, [m0, MF], [r0, P0, L0, Tc], args=(Ls, mn), method="LSODA", rtol=1e-8, atol=[1, 1, 1e20, 1e-3],
                  dense_output=True)
    return s


def photosphere(R, Ls_surf):
    Teff = (Ls_surf / (4 * np.pi * R**2 * SIG)) ** 0.25
    g = G * M / R**2
    P = 1e5
    for _ in range(60):
        P = 0.5 * P + 0.5 * (2 / 3) * g / kappa(rho_of(P, Teff), Teff)
    return Teff, P


def from_surface(R, Lsurf, Ls, rn):
    Teff, P = photosphere(R, Lsurf)
    s = solve_ivp(rhs, [M, MF], [R, P, Lsurf, Teff], args=(0.0, 1.0), method="LSODA", rtol=1e-8,
                  atol=[1, 1e-3, 1e20, 1e-3], first_step=1e-14 * M, dense_output=True)
    return s


def residual(x, Ls, rn):
    Pc, Tc, R, Lsurf = np.exp(x)
    try:
        NCALL[0] = 0
        with np.errstate(all="ignore"):
            a = from_centre(Pc, Tc, Ls, rn)
            b = from_surface(R, Lsurf, Ls, rn)
    except (ValueError, ZeroDivisionError, OverflowError):
        return np.full(4, 10.0)
    if not (a.success and b.success) or a.t[-1] > MF * 1.0001 or b.t[-1] < MF * 0.9999:
        return np.full(4, 10.0)
    ya, yb = a.y[:, -1], b.y[:, -1]
    if np.any(ya[[0, 1, 3]] <= 0) or np.any(yb[[0, 1, 3]] <= 0):
        return np.full(4, 10.0)
    return np.array([np.log(ya[0] / yb[0]), np.log(ya[1] / yb[1]), (ya[2] - yb[2]) / LSUN, np.log(ya[3] / yb[3])])


def solve(Ls, rn, guess):
    s = root(residual, np.log(guess), args=(Ls, rn), method="hybr", options=dict(xtol=1e-10))
    if not s.success or np.max(np.abs(s.fun)) > 1e-5:
        s2 = root(residual, s.x, args=(Ls, rn), method="lm", options=dict(xtol=1e-12))
        s = s2 if np.max(np.abs(s2.fun)) < np.max(np.abs(s.fun)) else s
    return s


def describe(x, Ls, rn):
    Pc, Tc, R, Lsurf = np.exp(x)
    a = from_centre(Pc, Tc, Ls, rn)
    mm = np.linspace(a.t[0], MF, 4000)
    r, P, L, T = a.sol(mm)
    rho = np.array([rho_of(p, t) for p, t in zip(P, T)])
    en = np.array([eps_nuc(d, t) for d, t in zip(rho, T)])
    b = from_surface(R, Lsurf, Ls, rn)
    m2 = np.linspace(MF, b.t[0], 4000)
    r2, P2, L2, T2 = b.sol(m2)
    rho2 = np.array([rho_of(p, t) for p, t in zip(P2, T2)])
    en2 = np.array([eps_nuc(d, t) for d, t in zip(rho2, T2)])
    Lnuc = np.trapezoid(en, mm) + np.trapezoid(en2[::-1], m2[::-1])
    conv_env = [m for m, p, t, l, rr, d in zip(m2, P2, T2, L2, r2, rho2)
                if 3 * kappa(d, t) * l * p / (16 * np.pi * A_RAD * C * G * m * t**4) > nabla_ad(p, t)]
    k = np.argmax(T)
    return dict(L_sink=Ls / LSUN, r_n=rn / RSUN, Tc=Tc, rho_c=rho_of(Pc, Tc), T_max=T[k], r_Tmax=r[k] / RSUN,
                R=R / RSUN, L_surf=Lsurf / LSUN, L_nuc=Lnuc / LSUN, T_eff=(Lsurf / (4 * np.pi * R**2 * SIG)) ** 0.25,
                m_conv_env=(M - min(conv_env)) / MSUN if conv_env else 0.0, rho_at_n=np.interp(rn, r, rho),
                T_at_n=np.interp(rn, r, T))


def main():
    guess = np.array([1.5e17, 1.35e7, 0.9 * RSUN, 0.7 * LSUN])
    s = solve(0.0, 0.05 * RSUN, guess)
    base = describe(s.x, 0.0, 0.05 * RSUN)
    print(f"ZAMS 1 Msun, no sink: T_c {base['Tc']:.3e} K, rho_c {base['rho_c']:.0f}, R {base['R']:.3f} Rsun, "
          f"L {base['L_surf']:.3f} Lsun (L_nuc {base['L_nuc']:.3f}), T_eff {base['T_eff']:.0f} K, "
          f"convective envelope {base['m_conv_env']:.3f} Msun; residual {np.max(np.abs(s.fun)):.1e}", flush=True)
    rows = [dict(base, ok=True)]
    for rn in (0.01 * RSUN, 0.03 * RSUN, 0.1 * RSUN):
        x = s.x.copy()
        fails = 0
        for f in np.logspace(-3, 0.5, 22):
            if fails >= 2:
                break
            Ls = f * base["L_surf"] * LSUN
            t = solve(Ls, rn, np.exp(x))
            err = np.max(np.abs(t.fun))
            ok = err < 1e-4
            if ok:
                fails = 0
                x = t.x
                d = describe(t.x, Ls, rn)
                d["ok"] = True
                rows.append(d)
                print(f"  r_n {rn / RSUN:.2f}, L_sink {f:.3g} L0: T_c {d['Tc']:.3e} (T_max {d['T_max']:.3e} at "
                      f"{d['r_Tmax']:.3f} Rsun), rho_c {d['rho_c']:.0f}, R {d['R']:.3f}, L_surf {d['L_surf']:.3f}, "
                      f"L_nuc {d['L_nuc']:.3f}, T_eff {d['T_eff']:.0f}; residual {err:.1e}", flush=True)
            else:
                print(f"  r_n {rn / RSUN:.2f}, L_sink {f:.3g} L0: no converged model (residual {err:.1e})", flush=True)
                rows.append(dict(L_sink=Ls / LSUN, r_n=rn / RSUN, ok=False))
                fails += 1
    D = pd.DataFrame(rows)
    D["lifetime_rel"] = base["L_nuc"] / D.L_nuc
    # heating law of the nugget: L_sink = A rho T^-1/2 at the nugget (A ~ eps^2 m_nugget); steady state needs A(L_sink)
    D["A_rel"] = D.L_sink * np.sqrt(D.Tc) / D.rho_c
    D["heating_boost"] = (D.rho_c / np.sqrt(D.Tc)) / (base["rho_c"] / np.sqrt(base["Tc"]))
    D.to_csv("data/heat_sink_star.csv", index=False)
    pd.set_option("display.width", 220)
    print("\n" + D[D.ok].to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    for rn in (0.01, 0.03, 0.1):
        g = D[(np.isclose(D.r_n, rn)) & D.ok & (D.L_sink > 0)]
        a = g.A_rel.values / g.A_rel.values[0]
        k = int(np.argmax(a))
        print(f"\nr_n = {rn} Rsun: largest converged L_sink {g.L_sink.max():.3g} Lsun; heating boost rho/sqrt(T) "
              f"{g.heating_boost.min():.3g}-{g.heating_boost.max():.3g}; nugget strength A(L_sink) / A(first): "
              + ", ".join(f"{v:.3g}" for v in a)
              + (f"  -> maximum at L_sink = {g.L_sink.values[k]:.3g} Lsun: stronger nuggets have no steady state"
                 if k < len(a) - 1 else "  -> monotonic over the converged range"))


if __name__ == "__main__":
    main()
