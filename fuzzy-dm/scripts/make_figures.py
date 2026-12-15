"""Фигуры: профили дисперсий с моделями и профиль правдоподобия по массе бозона.

Запуск: <python> scripts/make_figures.py
"""
import json
import pathlib
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from export_stars import PM_VARIANT  # noqa: E402
from galaxies import GAL  # noqa: E402

K4 = 4.740470
GALS = ["Fornax", "Sculptor", "UrsaMinor", "Draco"]
COL = {"nfw": "#444444", "zhao": "#1f77b4", "fdm_lo": "#d62728", "fdm_mid": "#ff7f0e", "fdm_best": "#2ca02c"}


def load(name, kind):
    p = ROOT / "results" / "fits" / f"{name}_{kind}.json"
    return json.loads(p.read_text()) if p.exists() else None


def profile_curve(prof):
    m = np.array(sorted(float(k) for k in prof))
    L = np.array([prof[f"{v:g}"]["lnL"] for v in m])
    return m, L


def fig_profiles():
    fig, ax = plt.subplots(3, 4, figsize=(15, 9.5), sharex="col")
    for j, n in enumerate(GALS):
        base, prof = load(n, "baseline"), load(n, "profile")
        los = json.loads((ROOT / "results" / "los" / f"{n}.json").read_text())
        pmp = ROOT / "results" / "pm" / f"{n}{PM_VARIANT[n]}.json"
        pm = json.loads(pmp.read_text()) if pmp.exists() else None
        conv = K4 * GAL[n]["D"] / 1e3  # мкс/год -> км/с
        a = los["annuli"]
        R = [x["R_med"] for x in a]
        ax[0, j].errorbar(R, [x["s"][0] for x in a], yerr=[[x["s"][0] - x["s"][1] for x in a],
                                                           [x["s"][2] - x["s"][0] for x in a]], fmt="ko", ms=4)
        if pm:
            for i, key in ((1, "sR_uas"), (2, "sT_uas")):
                aa = pm["annuli"]
                ax[i, j].errorbar([x["R_med"] for x in aa], [x[key][0] * conv for x in aa],
                                  yerr=[[(x[key][0] - x[key][1]) * conv for x in aa],
                                        [(x[key][2] - x[key][0]) * conv for x in aa]], fmt="ko", ms=4)
        curves = []
        if base:
            curves += [("NFW", base["nfw"]["summary"], COL["nfw"], "-"),
                       (f"Zhao, γ={base['zhao']['params']['gamma']:.2f}", base["zhao"]["summary"], COL["zhao"], "--")]
        if prof:
            m, L = profile_curve(prof)
            kb = f"{m[np.argmax(L)]:g}"
            curves.append((f"FDM best m22={kb}", prof[kb]["summary"], COL["fdm_best"], "-"))
            for mm, c in ((1.0, COL["fdm_lo"]), (5.0, COL["fdm_mid"])):
                k = f"{mm:g}"
                if k in prof and k != kb:
                    dl = 2 * (L.max() - prof[k]["lnL"])
                    curves.append((f"FDM m22={k} (Δχ²={dl:.1f})", prof[k]["summary"], c, ":"))
        for lab, sm, c, ls in curves:
            for i, key in enumerate(("s_los", "s_R", "s_T")):
                ax[i, j].plot(sm["R"], sm[key], color=c, ls=ls, lw=1.6, label=lab if i == 0 else None)
        ax[0, j].set_title(n)
        ax[0, j].legend(fontsize=7)
        for i in range(3):
            ax[i, j].set_xscale("log")
            ax[i, j].set_xlim(30, 2500)
            ax[i, j].set_ylim(0, 22)
            ax[i, j].axvline(GAL[n]["Rh"], color="0.8", lw=0.8)
        ax[2, j].set_xlabel("R (pc, circularized)")
    for i, lab in enumerate(("σ_los (km/s)", "σ_R on sky (km/s)", "σ_T on sky (km/s)")):
        ax[i, 0].set_ylabel(lab)
    fig.suptitle("Line-of-sight (literature) and Gaia DR4 proper-motion dispersion profiles; best-fit Jeans models")
    fig.tight_layout()
    fig.savefig(ROOT / "results" / "profiles.png", dpi=130)


def delta_chi2(name, tag=""):
    """-2 Delta lnL(m22) относительно лучшей из FDM-сетки и NFW (NFW = предел m22 -> бесконечность)."""
    prof, base = load(name, "profile" + tag), load(name, "baseline" + tag)
    if not prof:
        return None, None
    m, L = profile_curve(prof)
    ref = max(L.max(), base["nfw"]["lnL"] if base else -np.inf)
    return m, 2 * (ref - L)


def fig_likelihood(tag="", out="m22_profile.png", title="Soliton + NFW, free core radius: profile likelihood"):
    fig, ax = plt.subplots(figsize=(7.5, 5))
    tot, used = None, []
    for n in GALS:
        m, d = delta_chi2(n, tag)
        if m is None:
            continue
        ax.plot(m, d, "o-", ms=3, label=n)
        tot = d if tot is None else tot + d
        used.append(n)
    if tot is not None:
        ax.plot(m, tot - tot.min(), "k-", lw=2.2, label="sum, shared m22 (" + "+".join(used) + ")")
    for y, t in ((4, "2σ"), (9, "3σ")):
        ax.axhline(y, color="0.6", ls=":", lw=0.8)
        ax.text(0.32, y + 0.3, t, color="0.4", fontsize=8)
    ax.set_xscale("log")
    ax.set_ylim(-0.5, 45)
    ax.set_xlabel("m22 = m / 10⁻²² eV")
    ax.set_ylabel("−2 Δ ln L")
    ax.set_title(title)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(ROOT / "results" / out, dpi=130)
    return m, tot


def fig_variants(out="m22_variants.png"):
    """Сумма -2 Delta lnL по четырём галактикам для всех вариантов подгонки на одном рисунке."""
    import summarize as S
    labels = {"": "LOS + DR4 PM (baseline)", "_los": "LOS only (no Gaia PM)",
              "_strict": "strict core-halo relation", "_b3": "beta0 >= -3",
              "_seed7": "other optimizer seed", "_d2": "distance prior 2%"}
    style = {"": dict(color="k", lw=2.4), "_los": dict(color="tab:red", lw=2.2, ls="--")}
    fig, ax = plt.subplots(figsize=(7.5, 5))
    for tag, _ in S.VARIANTS:
        cs = [S.curve(n, tag) for n in GALS]
        if any(c is None for c in cs):
            continue
        tot = sum(c["d"] for c in cs)
        ax.plot(cs[0]["m"], tot - tot.min(), "o-", ms=3, label=labels[tag],
                **style.get(tag, dict(lw=1.1, alpha=0.8)))
    for y, t in ((4, "2σ"), (9, "3σ")):
        ax.axhline(y, color="gray", ls=":", lw=0.8)
        ax.text(0.32, y + 0.6, t, color="gray", fontsize=9)
    ax.set_xscale("log")
    ax.set_ylim(-0.5, 45)
    ax.set_xlabel("m22 = m / 10⁻²² eV")
    ax.set_ylabel("−2 Δ ln L, sum of Fornax+Sculptor+UMi+Draco")
    ax.set_title("Shared boson mass: robustness of the profile")
    ax.legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(ROOT / "results" / out, dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    fig_profiles()
    fig_likelihood()
    fig_likelihood(tag="_los", out="m22_profile_los.png", title="Line-of-sight velocities only (no Gaia PM)")
    fig_variants()
    print("figures written")
