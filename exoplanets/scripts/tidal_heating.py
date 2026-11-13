"""Tidal heating against irradiation for planets around brown dwarfs and moons of free-floating
planetary-mass objects.

    .venv/bin/python scripts/tidal_heating.py [--out results/tidal_heating]

Hosts (luminosity and radius against age from the ATMO 2020 equilibrium-chemistry tracks,
data/young_bd/atmo2020; BHAC15 for masses >= 0.01 Msun if ATMO is missing):
- a young brown dwarf of 20 M_Jup (typical of the K2 sample, scripts/k2_young_bd.py), with an
  Earth-like planet (1 M_E, 1 R_E);
- a free-floating object of 4 M_Jup with a moon of 1e-4 of its mass (the mass ratio of the
  Galilean satellites to Jupiter, Canup & Ward 2006): 0.13 M_E, 0.55 R_E, Mars-like.

Tides (synchronous rotation, small e, constant Q, the body's tides only):
    Edot = 21/2 (k2/Q) G M^2 R^5 n e^2 / a^6,  F_tide = Edot / (4 pi R^2),
    tau_e = 4/63 (Q/k2) (m/M) (a/R)^5 / n  (e-folding time of the eccentricity),
k2/Q = 0.3/100 for a rocky body (Io: k2/Q ~ 0.015, so the heat can be 5x larger).
Irradiation: S = L / (4 pi a^2); absorbed flux S (1 - A) / 4 with Bond albedo A = 0.3.
Surface classes for a rocky body with an Earth-like atmosphere (Barnes et al. 2009, 2013):
- "runaway": absorbed + tidal flux > 282 W/m^2 (runaway greenhouse, Goldblatt et al. 2013);
- "Io-like": tidal flux > 2 W/m^2 (global volcanism; Io has ~2.5 W/m^2);
- "temperate": absorbed + tidal between 60 W/m^2 (~0.25 S_E absorbed, the maximum-greenhouse
  outer edge for cool hosts) and 282 W/m^2, tidal flux < 2 W/m^2;
- "ice-covered ocean": colder than that, but tidal flux > 0.05 W/m^2 (Europa-like heat flow);
- "frozen": the rest.
Writes maps in (P, e) at several ages, the time evolution for a few orbits, and table.csv.
"""
import argparse
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

ROOT = Path(__file__).resolve().parent.parent
G = 6.674e-11
MSUN, RSUN, LSUN, AU = 1.989e30, 6.957e8, 3.828e26, 1.496e11
MJUP, MEARTH, REARTH = 1.898e27, 5.972e24, 6.371e6
DAY, YR = 86400.0, 3.156e7
S_EARTH = 1361.0
F_RG, F_TEMPERATE, F_IO, F_EUROPA = 282.0, 60.0, 2.0, 0.05
ALBEDO, K2Q = 0.3, 0.3 / 100
CLASSES = ["frozen", "ice-covered ocean", "temperate", "Io-like", "runaway"]
COLORS = ["#c9d6e3", "#7fb3d5", "#58a55c", "#e0a33a", "#c0392b"]


# ---------------------------------------------------------------- host tracks
def atmo_track(m_sun):
    """Age (yr), L (W), R (m) from ATMO 2020 (CEQ); None if the models are missing."""
    base = ROOT / "data" / "young_bd" / "atmo2020" / "x"
    files = sorted(base.rglob("*ATMO_CEQ*.txt"))
    files = [f for f in files if "evolutionary" in str(f).lower() or "tracks" in str(f).lower()]
    if not files:
        return None
    best = None
    for f in files:
        try:
            m = float(f.name.split("_")[0])
        except ValueError:
            continue
        if best is None or abs(np.log(m / m_sun)) < abs(np.log(best[0] / m_sun)):
            best = (m, f)
    d = pd.read_csv(best[1], sep=r"\s+", comment="#", header=None)
    # columns: Mass(Msun) Age(Gyr) Teff(K) log10(L/Ls) Radius(Rs) log g ...
    age, logl, r = d[1].to_numpy() * 1e9, d[3].to_numpy(), d[4].to_numpy()
    return dict(m=best[0], age=age, L=10**logl * LSUN, R=r * RSUN, src=f"ATMO2020 {best[0]} Msun")


def bhac_track(m_sun):
    rows = []
    for line in (ROOT / "data" / "young_bd" / "BHAC15_tracks.txt").read_text().splitlines():
        p = line.split()
        if len(p) == 13 and not line.startswith("!"):
            try:
                rows.append([float(x) for x in p[:6]])
            except ValueError:
                pass
    d = pd.DataFrame(rows, columns=["m", "logt", "teff", "logl", "logg", "r"])
    ms = d.m.unique()
    m = ms[np.argmin(np.abs(np.log(ms / m_sun)))]
    g = d[d.m == m]
    return dict(m=m, age=10**g.logt.to_numpy(), L=10**g.logl.to_numpy() * LSUN,
                R=g.r.to_numpy() * RSUN, src=f"BHAC15 {m} Msun")


def host_track(m_sun):
    t = atmo_track(m_sun)
    if t is None:
        if m_sun < 0.0099:
            raise SystemExit("ATMO 2020 models are needed below 0.01 Msun")
        t = bhac_track(m_sun)
    return t


def at_age(track, age_yr):
    la = np.log10(track["age"])
    L = 10 ** np.interp(np.log10(age_yr), la, np.log10(track["L"]))
    R = 10 ** np.interp(np.log10(age_yr), la, np.log10(track["R"]))
    return L, R


# ---------------------------------------------------------------- physics
def semi_major(M, P_d):
    return (G * M * (P_d * DAY) ** 2 / (4 * np.pi**2)) ** (1 / 3)


def f_tide(M, m, R, a, e, k2q=K2Q):
    n = np.sqrt(G * (M + m) / a**3)
    edot = 10.5 * k2q * G * M**2 * R**5 * n * e**2 / a**6
    return edot / (4 * np.pi * R**2)


def tau_e(M, m, R, a, k2q=K2Q):
    n = np.sqrt(G * (M + m) / a**3)
    return 4 / 63 / k2q * (m / M) * (a / R) ** 5 / n


def classify(f_abs, ft):
    tot = f_abs + ft
    c = np.zeros(np.shape(tot), dtype=int)  # frozen
    c[ft > F_EUROPA] = 1
    c[(tot >= F_TEMPERATE) & (tot <= F_RG) & (ft <= F_IO)] = 2
    c[(ft > F_IO) & (tot <= F_RG)] = 3
    c[tot > F_RG] = 4
    return c


def roche_period_d(M, rho_body):
    """Period at the fluid Roche limit, a = 2.44 R_host (rho_host/rho_body)^(1/3): P depends
    only on the density of the body."""
    return 2 * np.pi * np.sqrt((2.44**3) / (G * 4 / 3 * np.pi * rho_body)) / DAY


# ---------------------------------------------------------------- cases
CASES = [
    dict(key="bd20", title="20 M$_J$ brown dwarf, Earth-like planet", m_host=20 * MJUP / MSUN,
         m=1.0 * MEARTH, R=1.0 * REARTH, ages=[2e6, 1e7, 1e8, 1e9, 5e9]),
    dict(key="ffp4", title="4 M$_J$ free-floating object, Mars-like moon (1e-4 of its mass)",
         m_host=4 * MJUP / MSUN, m=1e-4 * 4 * MJUP, R=0.55 * REARTH,
         ages=[2e6, 1e7, 1e8, 1e9, 5e9]),
]
P_GRID = np.geomspace(0.2, 30, 300)
E_GRID = np.geomspace(1e-3, 0.3, 200)


def run_case(c, out):
    tr = host_track(c["m_host"])
    M = c["m_host"] * MSUN
    rho = c["m"] / (4 / 3 * np.pi * c["R"] ** 3)
    p_roche = roche_period_d(M, rho)
    a = semi_major(M, P_GRID)
    PP, EE = np.meshgrid(P_GRID, E_GRID)
    AA = semi_major(M, PP)
    FT = f_tide(M, c["m"], c["R"], AA, EE)
    rows = []
    fig, axes = plt.subplots(1, len(c["ages"]), figsize=(4 * len(c["ages"]), 4), sharey=True)
    cmap = ListedColormap(COLORS)
    for ax, age in zip(axes, c["ages"]):
        L, Rh = at_age(tr, age)
        S = L / (4 * np.pi * AA**2)
        f_abs = S * (1 - ALBEDO) / 4
        cl = classify(f_abs, FT)
        cl[PP < p_roche] = -1
        ax.pcolormesh(PP, EE, np.ma.masked_less(cl, 0), cmap=cmap, vmin=-0.5, vmax=4.5,
                      shading="auto")
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlim(P_GRID[0], P_GRID[-1])
        if p_roche > P_GRID[0]:
            ax.axvspan(P_GRID[0], p_roche, color="k", alpha=0.6)
        # orbits that stay eccentric for > 10 Myr without pumping
        te = tau_e(M, c["m"], c["R"], a) / YR
        p10 = P_GRID[np.argmax(te > 1e7)] if np.any(te > 1e7) else np.nan
        ax.axvline(p10, color="k", ls="--", lw=1)
        # graze limit for transit: R_host/a
        ax.set_title(f"{age / 1e6:g} Myr: L = {L / LSUN:.1e} L$_\\odot$, R = {Rh / RSUN:.2f} R$_\\odot$",
                     fontsize=9)
        ax.set_xlabel("orbital period (d)")
        for P in [0.5, 1, 2, 5, 10, 20]:
            aa = semi_major(M, P)
            S1 = L / (4 * np.pi * aa**2)
            for e in [0.001, 0.01, 0.05, 0.1]:
                ft = f_tide(M, c["m"], c["R"], aa, e)
                rows.append(dict(case=c["key"], age_myr=age / 1e6, P_d=P, e=e, a_au=aa / AU,
                                 S_over_SE=S1 / S_EARTH, F_abs=S1 * (1 - ALBEDO) / 4,
                                 F_tide=ft, cls=CLASSES[int(classify(np.array(S1 * (1 - ALBEDO) / 4),
                                                                    np.array(ft)))],
                                 tau_e_myr=tau_e(M, c["m"], c["R"], aa) / YR / 1e6,
                                 p_transit=min(1, Rh / aa), below_roche=P < p_roche))
    axes[0].set_ylabel("eccentricity")
    handles = [plt.Rectangle((0, 0), 1, 1, color=col) for col in COLORS]
    fig.legend(handles, CLASSES, loc="lower center", ncol=5, fontsize=9)
    fig.suptitle(f"{c['title']} ({tr['src']}); Roche limit at P = {p_roche:.2f} d; "
                 f"dashed: e decays in < 10 Myr to the left (needs pumping, as Io's)",
                 fontsize=10)
    fig.tight_layout(rect=[0, 0.07, 1, 0.94])
    fig.savefig(out / f"map_{c['key']}.png", dpi=110)
    plt.close(fig)

    # time evolution of irradiation vs tides for a few orbits
    ages = np.geomspace(1e6, 1e10, 200)
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for P, col in zip([1, 3, 10], ["C0", "C1", "C2"]):
        aa = semi_major(M, P)
        L = np.array([at_age(tr, t)[0] for t in ages])
        ax.plot(ages / 1e6, L / (4 * np.pi * aa**2) * (1 - ALBEDO) / 4, color=col,
                label=f"P = {P} d: absorbed starlight")
        for e, ls in [(0.01, ":"), (0.05, "--")]:
            ax.axhline(f_tide(M, c["m"], c["R"], aa, e), color=col, ls=ls, lw=1,
                       label=f"P = {P} d: tides, e = {e}")
    for y, lab in [(F_RG, "runaway greenhouse"), (F_TEMPERATE, "temperate (lower)"),
                   (F_IO, "Io-like volcanism"), (F_EUROPA, "Europa heat flow")]:
        ax.axhline(y, color="k", lw=0.6)
        ax.text(1.1, y * 1.15, lab, fontsize=7)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_ylim(1e-4, 1e5)
    ax.set_xlabel("age (Myr)"); ax.set_ylabel("surface flux (W/m$^2$)")
    ax.set_title(c["title"], fontsize=10)
    ax.legend(fontsize=6, ncol=2, loc="upper right")
    fig.tight_layout()
    fig.savefig(out / f"evolution_{c['key']}.png", dpi=110)
    plt.close(fig)
    print(f"{c['key']}: host track {tr['src']}, Roche-limit period {p_roche:.2f} d")
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/tidal_heating")
    args = ap.parse_args()
    out = ROOT / args.out
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for c in CASES:
        rows += run_case(c, out)
    d = pd.DataFrame(rows)
    d.to_csv(out / "table.csv", index=False)
    pd.set_option("display.width", 200)
    for key in d.case.unique():
        s = d[(d.case == key) & (d.e.isin([0.01, 0.05]))]
        print(s[["age_myr", "P_d", "e", "S_over_SE", "F_abs", "F_tide", "cls", "tau_e_myr",
                 "p_transit"]].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
