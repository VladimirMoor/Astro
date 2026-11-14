"""Automatic vetting metrics for the candidates of the K2 young-brown-dwarf search
(scripts/k2_young_bd_summary.py): one row per event (transit epoch with data) of every candidate
that survives the common-mode veto, in both light-curve sources.

    .venv/bin/python scripts/k2_young_bd_vet.py

For each event (window of the BLS duration around the event time) and each source:
- n_cad: cadences with data in the window; n_low: of them, below -3 sigma (point scatter);
- z: mean depth in the window / sigma_box(duration) of that light curve, after cleaning;
- n_other: other light curves of the campaign (same source) with a >= 6 sigma box event within
  0.25 d (a weaker common-mode test than the >= 4 light curves of the summary).
Per candidate:
- t14_h: central transit duration (b = 0) for the host at the BLS period; n_exp_cad: in-transit
  cadences expected per event;
- flags: SHORT (every event has <= 2 low cadences while a transit would give >= 4), ONE-SOURCE
  (the other source, where it has data, sees less than the depth of this one: the expected z
  there, z * sigma_box(this) / sigma_box(other), exceeds the measured one by sum / sqrt(n) > 3
  over the events), PERIODIC (>= 3 events that are each >= 3 sigma), SINUSOID (the search of the
  inverted light curve in the same period range finds P, P/2 or 2P: bumps as well as dips).
Writes <out>/vetting.csv (events) and <out>/vetting_summary.csv (candidates) for both sources.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import k2_young_bd as k  # noqa: E402

OUT = {"pdcsap": ROOT / "results/k2_young_bd", "everest": ROOT / "results/k2_young_bd/everest"}
CAD_H = 29.4 / 60


def cleaned(epic, c, source, cache={}):
    key = (str(epic), int(c), source)
    if key not in cache:
        if not k.lc_path(*key[:2], source).exists():
            cache[key] = None
        else:
            t, f, _, _ = k.load(*key)
            r, _, _ = k.clean(t, f)
            s_pt, nz = k.noise(r)
            cache[key] = (t, f, r, s_pt, np.array([x[0] for x in nz]))
    return cache[key]


def window(lc, T, dur_h):
    t, f, r, s_pt, sig = lc
    w = np.abs(t - T) < max(dur_h, 1.0) / 48
    x = r[w][np.isfinite(r[w])]
    s_box = np.exp(np.interp(np.log(max(dur_h, 1.0)), np.log(k.DUR_H), np.log(sig)))
    return dict(n_cad=len(x), n_low=int(np.sum(x < -3 * s_pt)), s_box=s_box,
                z=float(-x.mean() / s_box) if len(x) else np.nan)


def main():
    rows, summ = [], []
    for source, out in OUT.items():
        other = "pdcsap" if source == "everest" else "everest"
        per = pd.read_csv(out / "per_lc.csv", dtype={"epic": str})
        per = per[per.usable].set_index(["epic", "campaign"])
        ev = pd.read_csv(out / "events_6sigma.csv", dtype={"epic": str})
        cand = pd.read_csv(out / "candidates.csv", dtype={"epic": str, "bls_pass": str})
        cand = cand[cand.survives]
        for c in cand.itertuples():
            host = per.loc[(c.epic, c.campaign)]
            a = k.a_rsun(host.m_sun, c.P) / host.r_sun
            t14 = c.P / np.pi * np.arcsin(min(1.0, 1 / a)) * 24
            n_exp = t14 / CAD_H
            lc_s, lc_o = cleaned(c.epic, c.campaign, source), cleaned(c.epic, c.campaign, other)
            evs = []
            for T in map(float, str(c.times).split()):
                ws = window(lc_s, T, c.dur_h)
                wo = window(lc_o, T, c.dur_h) if lc_o is not None else dict(
                    n_cad=0, n_low=0, s_box=np.nan, z=np.nan)
                # depth of this source seen with the noise of the other
                wo["z_exp"] = ws["z"] * ws["s_box"] / wo["s_box"]
                g = ev[(ev.campaign == c.campaign) & (ev.epic != c.epic)
                       & (np.abs(ev.t - T) < 0.25)]
                e = dict(source=source, epic=c.epic, campaign=c.campaign, bls_pass=c.bls_pass,
                         P=c.P, T=T, dur_h=c.dur_h, **ws,
                         **{f"{a_}_{other[:3]}": b for a_, b in wo.items()},
                         n_other=g.epic.nunique())
                rows.append(e)
                evs.append(e)
            e = pd.DataFrame(evs)
            zo = e[f"z_{other[:3]}"]
            short = bool((e.n_low <= 2).all() and n_exp >= 4)
            o = e[e[f"n_cad_{other[:3]}"] > 0]
            deficit = float((o[f"z_exp_{other[:3]}"] - o[f"z_{other[:3]}"]).sum()
                            / np.sqrt(len(o))) if len(o) else np.nan
            one_src = bool(deficit > 3)
            periodic = bool((e.z >= 3).sum() >= 3)
            pre = "s" if str(c.bls_pass).startswith("s") else ""
            pi = host[f"{pre}inv_p"]
            sinus = bool(any(abs(pi / (c.P * m) - 1) < 0.01 for m in (0.5, 1, 2)))
            summ.append(dict(source=source, epic=c.epic, campaign=c.campaign,
                             bls_pass=c.bls_pass, region=c.region, spt=c.spt, P=c.P,
                             depth=c.depth, dur_h=c.dur_h, snr=c.snr, n_ev=len(e),
                             t14_h=t14, n_exp_cad=n_exp, max_n_low=int(e.n_low.max()),
                             z_med=float(e.z.median()), z_other_med=float(zo.median()),
                             z_other_exp=float(e[f"z_exp_{other[:3]}"].median()),
                             deficit=deficit,
                             n_other_max=int(e.n_other.max()),
                             flags=" ".join(f for f, b in [("SHORT", short),
                                                           ("ONE-SOURCE", one_src),
                                                           ("PERIODIC", periodic),
                                                           ("SINUSOID", sinus)] if b)))
        pd.DataFrame([r for r in rows if r["source"] == source]).to_csv(out / "vetting.csv",
                                                                        index=False)
        s = pd.DataFrame([r for r in summ if r["source"] == source])
        s.to_csv(out / "vetting_summary.csv", index=False)
        pd.set_option("display.width", 250)
        print(f"\n{source}: {len(s)} candidates")
        print(s.drop(columns="source").round(3).to_string(index=False))


if __name__ == "__main__":
    main()
