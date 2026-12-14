"""Bondi-nugget hypothesis, part 10 (new idea): nuggets inside mirror WHITE DWARFS.

A mirror star that leaves the main sequence keeps its ordinary nugget at the centre, and the mirror white dwarf goes
on accreting by Bondi-Hoyle (rate ~ M^2). The mirror matter around the nugget is now ~1e4 times denser than a solar
core (rho_c ~ 3.5e6 g/cm^3 for 0.6 Msun C/O), so:
 1. Structure. The nugget is held by the mirror WD's harmonic potential, g = omega^2 r with omega^2 = 4/3 pi G rho_c,
    plus its own gravity, and supported by electron degeneracy + thermal pressure (isothermal at T, solved here
    for T = 1e4 K "cold" and T = T_c "hot"). The photosphere is where the column above is 2/3 g/cm^2.
 2. Heating. Every ordinary gram is heated by the mirror plasma at q = q_A (1.5e7/T_c)^(1/2), q_A the
    Armstrong+2023 / Cabral+2026 rate per unit mass, 0.45 eps^2 (rho/rho_sun) X / m_H [W/kg], with rho/rho_sun
    = 3.5e6/150 (no Pauli blocking of the mirror electrons; a factor-0.1 case is run as a check). Layers reach T_c
    except an outer "cool" column Sigma_c, whose heat diffuses out: with F(Sigma) = q (Sigma_c - Sigma) and
    T^4 = (3 kappa / 4 sigma) int F dSigma one gets Sigma_c = sqrt(8 sigma T_c^4 / (3 kappa q)) and the surface flux
    F_0 = q Sigma_c = sqrt(8 sigma T_c^4 q / (3 kappa)); kappa = 0.34 (electron scattering) or 10 (Kramers-like).
    Floor: the Mestel envelope without heating, T_env = T_eff,WD(T_c) (g_n/g_WD)^(1/4). T_n never exceeds T_c.
 3. Energy. The nugget drains the mirror WD: C dT_c/dt = -L_own(T_c) - L_n, C = 1.06e40 erg/K (0.6 Msun C/O ions),
    L_own = K T_c^3.5 (Mestel, calibrated so that L = 1e-3 Lsun at 0.73 Gyr). Large eps cools the mirror WD fast.
 4. Population. Mirror WDs are assumed to have the same number per unit stellar mass and the same cooling-age
    distribution as ordinary ones: every ordinary Gaia DR4 WD within 100 pc (completeness-weighted, script 31 machinery)
    gets a mirror twin with weight f rho_DM / rho_* = 0.235 f (rho_* = 0.043 Msun/pc^3, McKee+2015). The twin has the
    cooling age of its template (Mestel, from the template's luminosity at R_WD = 0.0125 Rsun, T from BP-RP).
 5. Nugget masses after the progenitor's main sequence and the WD phase: 4e27 g (disk kinematics), 4e23 g (halo).
 6. Limit: boxes |dBP-RP| < 0.2, |dM_G| < 0.5 on a grid over the twins; expected twins per unit f in each box vs the
    observed DR4 sources (counts.n_obs, horizon and completeness as for the other limits); Bonferroni over boxes.
Single-threaded, low priority. Outputs: data/mirror_wd.csv, data/mirror_wd.log, figures/mirror_wd.png
"""
import importlib
import os
import sys

os.environ.setdefault("OMP_NUM_THREADS", "1")
import matplotlib  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402
from scipy.stats import chi2  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, "scripts")
import counts  # noqa: E402

em = importlib.import_module("41_bondi_emulator")

G, KB, MU, ME, CL, HPL, SIG = 6.674e-8, 1.3807e-16, 1.6605e-24, 9.1094e-28, 2.998e10, 6.6261e-27, 5.6704e-5
MH, LSUN, RSUN, MSUN, YR = 1.6726e-24, 3.828e33, 6.957e10, 1.989e33, 3.156e7
RHO_WD, M_WD, R_WD = 3.5e6, 0.6, 0.0125 * 6.957e10
OMEGA2 = 4 / 3 * np.pi * G * RHO_WD
G_WD = G * M_WD * MSUN / R_WD**2
C_HEAT = 1.5 * KB * M_WD * MSUN / (14 * MU)
SIGMA_PH = 2 / 3
RATIO = 0.0101 / 0.043
X_N = 0.70


# ---------------- equation of state of the ordinary nugget ----------------
def p_of_rho(rho, T, X=X_N):
    ne = rho * (1 + X) / 2 / MU
    ni = rho * (X + (1 - X) / 4) / MU
    x = HPL / (ME * CL) * (3 * ne / (8 * np.pi)) ** (1 / 3)
    pdeg = np.pi * ME**4 * CL**5 / (3 * HPL**3) * (x * (2 * x * x - 3) * np.sqrt(1 + x * x) + 3 * np.arcsinh(x))
    small = x < 1e-3
    pdeg = np.where(small, (3 / np.pi) ** (2 / 3) * HPL**2 / (20 * ME) * ne ** (5 / 3), pdeg)
    return np.sqrt(pdeg**2 + (ne * KB * T) ** 2) + ni * KB * T


_tab = {}


def rho_of_p(P, T):
    key = round(np.log10(T), 3)
    if key not in _tab:
        lr = np.linspace(-14, 11, 5001)
        _tab[key] = (np.log10(p_of_rho(10**lr, T)), lr)
    lp, lr = _tab[key]
    return 10 ** np.interp(np.log10(P), lp, lr)


def integrate(rho_c, T):
    """Returns (mass, photospheric radius) of an isothermal nugget with central density rho_c."""
    P0 = p_of_rho(rho_c, T)
    r0 = 1.0
    y0 = [np.log(P0), 4 / 3 * np.pi * r0**3 * rho_c]

    def rhs(r, y):
        P = np.exp(y[0])
        rho = rho_of_p(P, T)
        g = OMEGA2 * r + G * y[1] / r**2
        return [-rho * g / P, 4 * np.pi * r * r * rho]

    def surf(r, y):
        return y[0] - np.log((OMEGA2 * r + G * y[1] / r**2) * SIGMA_PH)
    surf.terminal = True
    s = solve_ivp(rhs, [r0, 3e9], y0, events=surf, rtol=1e-6, atol=[1e-8, 1.0], max_step=1e7)
    if s.t_events[0].size:
        return s.y_events[0][0][1], s.t_events[0][0]
    return s.y[1][-1], s.t[-1]


def radius(m, T):
    lo, hi = -10.0, 10.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        mm, R = integrate(10**mid, T)
        if mm > m:
            hi = mid
        else:
            lo = mid
        if hi - lo < 1e-3:
            break
    return integrate(10 ** (0.5 * (lo + hi)), T)[1]


# ---------------- mirror WD cooling with the nugget sink ----------------
T_TEMPLATE_L, T_TEMPLATE_AGE = 1e-3 * LSUN, 0.73e9 * YR
TC_REF = T_TEMPLATE_AGE * T_TEMPLATE_L / (0.4 * C_HEAT)
K_OWN = T_TEMPLATE_L / TC_REF**3.5


def l_own(Tc):
    return K_OWN * Tc**3.5


def teff_wd(Tc):
    return (l_own(Tc) / (4 * np.pi * R_WD**2 * SIG)) ** 0.25


KAPPA = 0.34


def nugget_T(Tc, eps, R, qscale, m):
    """Nugget photospheric temperature: diffusion of the internal heating through the cool outer column, with the
    Mestel envelope (no heating) as a floor; the flux can never exceed the whole heating q m / (4 pi R^2), nor
    sigma T_c^4."""
    q = 0.45 * eps**2 * (RHO_WD / 150.0) * X_N / (MH / 1e3) * 1e4 * (qscale(Tc) if callable(qscale) else qscale) * np.sqrt(1.5e7 / Tc)    # erg/s/g
    f0 = np.sqrt(8 * SIG * Tc**4 * q / (3 * KAPPA))
    f_env = SIG * (teff_wd(Tc) * (OMEGA2 * R / G_WD) ** 0.25) ** 4
    f = min(max(f0, f_env), q * m / (4 * np.pi * R**2), SIG * Tc**4)
    return (f / SIG) ** 0.25


def evolve(eps, Rfun, qscale, ages, m):
    """T_c and nugget T_n at the given cooling ages [yr]; start at T_c = 1e8 K."""
    def rhs(t, y):
        Tc = max(y[0], 1e3)
        R = Rfun(Tc)
        Tn = nugget_T(Tc, eps, R, qscale, m)
        return [-(l_own(Tc) + 4 * np.pi * R**2 * SIG * Tn**4) / C_HEAT]
    s = solve_ivp(rhs, [0, ages.max() * YR], [1e8], t_eval=ages * YR, method="LSODA", rtol=1e-5)
    Tc = np.maximum(s.y[0], 1e3)
    Tn = np.array([nugget_T(T, eps, Rfun(T), qscale, m) for T in Tc])
    R = np.array([Rfun(T) for T in Tc])
    return Tc, Tn, R


# ---------------- ordinary WD templates (DR4 100 pc) ----------------
def templates():
    em._bb = em._load_bb()
    Tg = np.logspace(np.log10(3000), np.log10(2e5), 400)
    brg = np.array([em._bb(T, 0.01 * RSUN / 100)[1] for T in Tg])
    order = np.argsort(brg)

    def t_of_br(br):
        return np.interp(br, brg[order], Tg[order])
    rows = []
    sel = (counts.MGo > 7.0 + 3.0 * counts.BRo) & (counts.BRo < 1.6) & (counts.Do < np.array([counts.dmax(m) for m in counts.MGo]))
    for MG, BR in zip(counts.MGo[sel], counts.BRo[sel]):
        rows.append((MG, BR, 1.0))
    h = (counts.HM > 7.0 + 3.0 * counts.HC) & (counts.HC < 1.6) & (counts.HM > 8.0)
    for MG, BR, n in zip(counts.HM[h], counts.HC[h], counts.HN[h]):
        rows.append((MG, BR, float(n)))
    T = pd.DataFrame(rows, columns=["MG", "BR", "n"])
    T["V"] = [counts.volume(a, b, True) for a, b in zip(T.MG, T.BR)]
    T["dens"] = T.n / T.V
    T["Teff"] = t_of_br(T.BR.values)
    L = 4 * np.pi * R_WD**2 * SIG * T.Teff**4
    T["age_yr"] = 0.4 * C_HEAT * (L / K_OWN) ** (1 / 3.5) / L / YR
    return T


def limit(twins, label):
    """Best box (Bonferroni) for twins with columns MG, BR, w (expected per unit f = 0.235 * dens * V_twin)."""
    tw = twins[np.isfinite(twins.MG) & (twins.MG < 22)].copy()
    if not len(tw):
        return np.inf, None, 0
    tw["s"] = [RATIO * d * counts.volume(a, b, True) for d, a, b in zip(tw.dens, tw.MG, tw.BR)]
    tw = tw[tw.s > 0]
    best = (np.inf, None)
    cand = []
    for bc in np.arange(np.floor(tw.BR.min() * 10) / 10, tw.BR.max() + 0.1, 0.1):
        for mc in np.arange(np.floor(tw.MG.min() * 4) / 4, tw.MG.max() + 0.25, 0.25):
            inb = (np.abs(tw.BR - bc) < 0.2) & (np.abs(tw.MG - mc) < 0.5)
            s = tw.s[inb].sum()
            if s > 0:
                cand.append((bc, mc, s))
    nb = max(len(cand), 1)
    for bc, mc, s in cand:
        n = counts.n_obs(mc, bc)
        f = 0.5 * chi2.ppf(1 - 0.05 / nb, 2 * (n + 1)) / s
        if f < best[0]:
            best = (f, (round(float(bc), 2), round(float(mc), 2), int(n), round(float(s), 1)))
    return best[0], best[1], nb


def main():
    T = templates()
    print(f"ordinary WD templates: {len(T)} entries, {T.n.sum():.0f} objects, density {T.dens.sum():.2e} pc^-3, "
          f"cooling ages {np.percentile(T.age_yr, 5):.2e}-{np.percentile(T.age_yr, 95):.2e} yr (5-95%)")
    print(f"mirror-WD model: omega^2 = {OMEGA2:.3f} s^-2, g_WD = {G_WD:.2e}, C = {C_HEAT:.2e} erg/K, "
          f"K_own fixes T_c = {TC_REF:.2e} K at L = 1e-3 Lsun")
    Tgrid = np.logspace(3.5, 8, 19)
    Rtab = {}
    print("\nnugget photospheric radius [km]: mass, T -> R (isothermal at T)")
    for m in (4e23, 4e25, 4e27, 4e28):
        R = np.array([radius(m, t) for t in Tgrid])
        Rtab[m] = R
        print(f"  m = {m:.0e} g: " + " ".join(f"{t:.0e}:{r / 1e5:.0f}" for t, r in zip(Tgrid[::3], R[::3])), flush=True)
    ages = np.logspace(6, np.log10(1.3e10), 60)
    rows, lims = [], []
    for m in (4e27, 4e23):
        for mode in ("hot", "cold"):
            Rf = (lambda Tc, m=m: float(np.interp(np.log10(Tc), np.log10(Tgrid), Rtab[m]))) if mode == "hot" else \
                 (lambda Tc, m=m: float(Rtab[m][0]))
            for qscale in (1.0, 0.01):
                for eps in np.logspace(-18, -10, 17):
                    Tc, Tn, R = evolve(eps, Rf, qscale, ages, m)
                    a = np.clip(T.age_yr.values, ages[0], ages[-1])
                    tn = np.interp(np.log10(a), np.log10(ages), Tn)
                    rr = np.interp(np.log10(a), np.log10(ages), R)
                    tc = np.interp(np.log10(a), np.log10(ages), Tc)
                    mg, br = np.array([em._bb(x, y / 100) for x, y in zip(tn, rr)]).T
                    tw = pd.DataFrame(dict(MG=mg, BR=br, dens=T.dens.values))
                    f, box, nb = limit(tw, "")
                    med = np.median(np.repeat(mg, 1))
                    lims.append(dict(m=m, radius=mode, qscale=qscale, eps=eps, f_max=f, box=str(box), n_boxes=nb,
                                     MG_med=float(np.average(mg, weights=T.dens)), Tn_med=float(np.median(tn)),
                                     Tc_at_1Gyr=float(np.interp(9, np.log10(ages), Tc)),
                                     R_km=float(np.median(rr) / 1e5)))
                    rows.append(pd.DataFrame(dict(m=m, radius=mode, qscale=qscale, eps=eps, age=a, Tc=tc, Tn=tn, R=rr, MG=mg, BR=br,
                                                  dens=T.dens.values)))
                print(f"  m {m:.0e} {mode} q x{qscale} done", flush=True)
    L = pd.DataFrame(lims)
    L.to_csv("data/mirror_wd.csv", index=False)
    pd.concat(rows).to_csv("data/mirror_wd_twins.csv.gz", index=False)
    return L, pd.concat(rows)


def summary(L):
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 40)
    print("\n95% limit on f from mirror-WD nuggets (best box, Bonferroni); twins' median nugget T and density-weighted M_G:")
    print(L[["m", "radius", "qscale", "eps", "f_max", "Tn_med", "MG_med", "Tc_at_1Gyr", "R_km", "box"]]
          .to_string(index=False, float_format=lambda x: f"{x:.3g}"))


def plot(W):
    fig, ax = plt.subplots(figsize=(8, 7))
    sub = W[(W.m == 4e27) & (W.radius == "hot") & (W.qscale == 1.0)]
    for e, col in [(1e-17, "tab:blue"), (1e-16, "tab:green"), (1e-15, "tab:orange"), (1e-13, "tab:red")]:
        g = sub[np.isclose(np.log10(sub.eps), np.log10(e), atol=0.01)]
        ax.scatter(g.BR, g.MG, s=3, color=col, alpha=0.4, label=f"ε = {e:.0e}")
    ax.scatter(counts.BRo, counts.MGo, s=1, color="k", alpha=0.15, label="Gaia DR4 100 pc (M_G ≥ 14)")
    ax.invert_yaxis(); ax.set_xlim(-0.8, 2.5); ax.set_ylim(24, 8)
    ax.set_xlabel("BP−RP"); ax.set_ylabel("M_G"); ax.legend(fontsize=8, markerscale=4)
    ax.set_title("Nuggets inside mirror white dwarfs (4e27 g), twins of the DR4 100 pc WDs")
    plt.tight_layout(); plt.savefig("figures/mirror_wd.png", dpi=120)
    print("saved figures/mirror_wd.png")


if __name__ == "__main__":
    L, W = main()
    summary(L)
    plot(W)
