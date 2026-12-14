"""Bondi-nugget hypothesis, part 23: nugget structure re-solved with the heating distributed layer by layer.

Sections 18o / 18f-62 took K_eff as the mass-weighted mean of the local enhancement K_loc over a structure solved with
UNIFORM heating per gram. Here the structure itself is solved with dL/dm = alpha K_loc(T, rho), where
  K_loc = N + (1 - x) E_b + x [E_b S_n + I(T) N / N_noD S_n]       (script 55; per rho_core, from script 54)
includes the self-consistent channel 'mirror nuclei -> free ordinary electrons' I(T) (strong in cold ionised gas).
K_loc(T, rho) is tabulated on a (log T, log rho) grid and interpolated. The solver equations are those of
scripts/nugget_structure.py with L(r) as an extra variable (its integrate() is replaced at run time; at_mass and
model are reused). Opacity: Freedman below 5000 K (script 59).
For every threshold model of script 62 (rho_core, kinematics, nugget mass, eps at threshold):
  * uniform heating with the published rate x K_eff  -> L_u, T_u  (what 18o / 62 assumed);
  * layered heating with the published rate x K_loc  -> L_l, T_l;
  r = L_l / L_u shifts the threshold eps by 1/sqrt(r) (eps enters only through eps^2 K).
Outputs: data/layered_heating.csv, data/layered_heating.log
"""
import importlib
import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402
from scipy.interpolate import RegularGridInterpolator  # noqa: E402

sys.path.insert(0, "scripts")
import nugget_structure as ns  # noqa: E402

s53 = importlib.import_module("53_electron_channels")
s55 = importlib.import_module("55_nugget_ionization")
s59 = importlib.import_module("59_freedman_opacity")
LSUN_W = 3.828e26
LT = np.linspace(2.5, 8.0, 56)
LR = np.linspace(-10.0, 6.0, 65)       # SI density
_orig_integrate = ns.integrate


def k_table(b):
    K = np.empty((len(LT), len(LR)))
    for i, lt in enumerate(LT):
        T = 10**lt
        I = s53.i_channel(T) * b.N / b.N_noD
        for j, lr in enumerate(LR):
            x = float(s55.x_ion(np.array([T]), np.array([10**lr]))[0])
            Sn = s55.S_nugget(10**lr, T)
            K[i, j] = b.N + (1 - x) * b.Eb_e + x * (b.Eb_e * Sn + I * Sn)
    f = RegularGridInterpolator((LT, LR), np.log(K), bounds_error=False, fill_value=None)
    return lambda T, rho: float(np.exp(f([[np.log10(max(T, 10**LT[0])), np.clip(np.log10(max(rho, 1e-300)), LR[0], LR[-1])]])[0]))


KLOC = [None]


def integrate_layered(xi, rho_ms_frac, rho_c, T_c, self_gravity=True, rtol=1e-6, tau0=2 / 3):
    """nugget_structure.integrate with dL/dm = alpha K_loc(T, rho)."""
    Kl = KLOC[0]
    rho_ms = rho_ms_frac * ns.RHO_SUN
    alpha = ns.X / ns.MH * rho_ms_frac * xi
    P_c = ns.KB / ns.MMM * rho_c * T_c + ns.A_RAD * T_c**4 / 3
    h = np.sqrt(3 * ns.KB * T_c / (ns.MMM * 4 * np.pi * ns.G * (rho_ms + rho_c)))
    r0 = 1e-4 * h
    m0 = 4 / 3 * np.pi * r0**3 * rho_c
    ncall = [0]

    def rhs(r, y):
        ncall[0] += 1
        if ncall[0] > 60000:
            raise ValueError("runaway integration")
        lnP, lnT, m, L = y
        P, T = np.exp(lnP), np.exp(lnT)
        rho = max(ns.rho_of(P, T), 1e-300)
        m_ms = 4 / 3 * np.pi * r**3 * rho_ms
        g = ns.G * (m_ms + (m if self_gravity else 0.0)) / r**2
        beta = min(max(1 - ns.A_RAD * T**4 / (3 * P), 1e-8), 1.0)
        nr = 3 * ns.kappa(T, rho) * L * P / (16 * np.pi * ns.A_RAD * ns.C * ns.G * (m_ms + m) * T**4)
        nab = min(nr, ns.nabla_ad(beta))
        dlnP = -rho * g / P
        dm = 4 * np.pi * r**2 * rho
        return [dlnP, nab * dlnP, dm, alpha * Kl(T, rho) * dm]

    def vanish(r, y):
        return ns.rho_of(np.exp(y[0]), np.exp(y[1])) / rho_c - 1e-13
    vanish.terminal = True
    y0 = [np.log(P_c), np.log(T_c), m0, alpha * Kl(T_c, rho_c) * m0]
    try:
        with np.errstate(all="ignore"):
            s = solve_ivp(rhs, [r0, 1e5 * h], y0, events=[vanish], method="LSODA", rtol=rtol, atol=[1e-12, 1e-12, 1e-12, 1e-30],
                          dense_output=True, first_step=r0)
    except ValueError:
        return None
    if s.status < 0 or len(s.t) < 3:
        return None
    r_end = s.t[-1]
    rr = np.unique(np.concatenate([s.t, np.linspace(0.3 * r_end, r_end, 1500)]))
    rr = rr[rr >= r0]
    yy = s.sol(rr)
    P, T = np.exp(yy[0]), np.exp(yy[1])
    rho = np.maximum(ns.rho_of(P, T), 1e-300)
    kr = ns.kappa_v(T, rho) * rho
    tau = np.concatenate([np.cumsum((0.5 * (kr[1:] + kr[:-1]) * np.diff(rr))[::-1])[::-1], [0.0]])
    if not np.isfinite(tau[0]) or tau[0] < tau0:
        return None
    i = np.where(tau >= tau0)[0][-1]
    w = (tau[i] - tau0) / (tau[i] - tau[i + 1])
    R = rr[i] + w * (rr[i + 1] - rr[i])
    lnP, lnT, m, L = s.sol(R)
    Tp = np.exp(lnT)
    g = ns.G * (4 / 3 * np.pi * R**3 * rho_ms + m) / R**2
    return dict(L=L, R=R, T=Tp, Teff=(L / (4 * np.pi * R**2 * ns.SIG)) ** 0.25, M=m, g=g, tau_c=tau[0],
                mismatch=np.log(L / (4 * np.pi * R**2 * ns.SIG * Tp**4)), m_ms_R=4 / 3 * np.pi * R**3 * rho_ms, R_end=r_end)


def main():
    ns.kappa, ns.kappa_v = s59.kappa, s59.kappa_v
    B = pd.read_csv("data/born_channels.csv")
    T62 = pd.read_csv("data/dim_nuggets_thresholds.csv")
    S44 = pd.read_csv("data/saturation.csv")
    rows = []
    t0 = time.time()
    for _, t in T62.iterrows():
        b = B[B.rho_core == t.rho_core].iloc[0]
        KLOC[0] = k_table(b)
        logM = S44[(S44.rho_core == t.rho_core) & (S44.kin == t.kin)].sort_values("eps").logM.values[0]
        M = 10**logM / 1e3
        xi_pub = 0.45 * t.threshold**2                       # published rate at the threshold eps
        ns.integrate = _orig_integrate
        ou = ns.model(xi_pub * t.K_eff, t.rho_core, M)       # uniform, x K_eff
        ns.integrate = integrate_layered
        ol = ns.model(xi_pub, t.rho_core, M)                 # layered, x K_loc
        ns.integrate = _orig_integrate
        d = dict(rho_core=t.rho_core, kin=t.kin, logM=logM, eps=t.threshold, K_eff=t.K_eff)
        if ou is not None:
            d.update(L_u=ou["L"] / LSUN_W, T_u=ou["Teff"], R_u=ou["R"] / 6.957e8, Tc_u=ou["T_c"])
        if ol is not None:
            d.update(L_l=ol["L"] / LSUN_W, T_l=ol["Teff"], R_l=ol["R"] / 6.957e8, Tc_l=ol["T_c"])
        if ou is not None and ol is not None:
            d["r"] = d["L_l"] / d["L_u"]
            d["threshold_layered"] = t.threshold / np.sqrt(d["r"])
        rows.append(d)
        print(f"  rho {t.rho_core:6g} {t.kin}: eps {t.threshold:.2g}, uniform L {d.get('L_u', np.nan):.3g} Lsun T {d.get('T_u', np.nan):.0f} K; "
              f"layered L {d.get('L_l', np.nan):.3g} T {d.get('T_l', np.nan):.0f} K -> r = {d.get('r', np.nan):.3f} "
              f"[{time.time() - t0:.0f} s]", flush=True)
    D = pd.DataFrame(rows)
    D.to_csv("data/layered_heating.csv", index=False)
    pd.set_option("display.width", 220)
    print("\n" + D.to_string(index=False, float_format=lambda v: f"{v:.3g}"))


if __name__ == "__main__":
    main()
