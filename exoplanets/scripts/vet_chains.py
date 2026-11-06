"""Vet the chains of a stage-3 run (eclipsing binaries, or single stars: eb = 0 in the sample).

    .venv/bin/python scripts/vet_chains.py eb_detached

For every chain of every star in results/single_events/<name>/ (scripts/single_events.py):
Binary checks (ratio, eclipse_frac, mask_frac, phase_r) apply only to stars with eb = 1.
- ratio: chain period / binary period. A circumbinary orbit is stable only beyond ~2-4 binary
  separations (Holman & Wiegert 1999), i.e. a period ratio above ~3-8; below 3.5 the signal
  cannot be a planet around both stars (a background or bound third source, or a residual).
- eclipse_frac: share of members within 0.06 in phase of a primary or secondary eclipse of the
  binary (Villanova ephemeris; eclipse residuals that drifted out of the mask, e.g. through ETVs).
- mask_frac: share of members within max(0.5 d, 1.5 durations) of a masked cadence (residuals at
  the edge of an eclipse mask; at a fixed binary phase they line up with a strict period, e.g. 240 d
  = 37.5 binary periods of KIC 6182849, just before every primary eclipse).
- phase_r: concentration of the member phases modulo the binary period (1: all at one phase,
  a residual of some eclipse the catalogue does not list; a circumbinary planet has random phases).
- koi: a KOI of the same star with a period within 3% of the chain's or of a multiple of it.
- strict: O-C rms below 0.3 durations (a strictly periodic signal, not the target of the search).
- dirty: the star has more than 40 "ok" events outside the chain (an eclipse mask that failed:
  chains among hundreds of residuals are chance alignments; the chain's own events are not counted,
  or a planet with 60 transits would be dirt).
- rolling_band: at least half of the members have more than 25% of the cadences within +-1 d flagged
  as rolling band (SAP_QUALITY bits 18-19, ttv.lightcurve.load_quality): electronic bands on some CCD
  channels, met once per Kepler year as the star returns to the channel (KIC 10275409: 20 of 22 dips
  on channel 26). A single flagged member is allowed: real events do fall on flagged days (an eclipse
  of the known triple KIC 11495766 at BKJD 1346.0 has 28% flagged; "at least 3 clean members" would
  have dropped it), while none of the 47 transits of the 10 Kepler circumbinary controls is flagged.
  Checked only for chains passing the other tests.
- channel_bound: all members fall in one Kepler season (quarter mod 4, i.e. on one CCD channel) and the
  star's dips (ok, outlier, step, weak) crowd into that season beyond chance (binomial on the share of
  data in each season, x4 seasons, p < 0.01). Image artefacts of a channel that the rolling-band flag
  misses, e.g. KIC 7418766: 7 of 9 dips on channel 83, where the Kepler pipeline also made a 373.7-d
  (one Kepler year) TCE that never became a KOI. Checked only for chains passing the other tests.
- noisy: more than 40 events flagged outlier or step (junk cadences, spots, systematics: the
  "ok" events of such a star are mostly the same junk; the Kepler circumbinary controls have <= 20).
Writes results/single_events/<name>/chains_vetted.csv (all chains) and candidates.csv (the
best chain per star among those that pass: ratio >= 3.5, eclipse_frac < 0.5, mask_frac < 0.5, phase_r < 0.8,
neither dirty nor noisy, not rolling_band).
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binom

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from ttv.eclipses import eclipse_mask_from_data, villanova_ephemeris  # noqa: E402
from ttv.lightcurve import load_kepler, load_quality, rolling_band_frac  # noqa: E402

RB_FRAC = 0.25        # a member is "rolling band" when this share of cadences within +-1 d is flagged


def vet(name):
    root = ROOT / "results" / "single_events" / name
    sample = pd.read_csv(ROOT / "samples" / f"{name}.csv").drop_duplicates("name").set_index("name")
    kois = pd.read_csv(ROOT / "samples" / "cumulative_ephemerides.csv")
    stars = {}
    for line in (root / "summary.jsonl").read_text().splitlines():
        r = json.loads(line)
        if r.get("status") != "error":
            stars[r["name"]] = r
    rows = []
    for star, s in stars.items():
        path = root / star / "chains.csv"
        if not s.get("n_chains") or not path.exists():
            continue
        eb = bool(s.get("eb"))
        main, p_eb, masked = None, np.nan, np.array([])
        if eb:
            eph = json.loads((ROOT / "data" / "villanova" / f"{s['kic']}.json").read_text())
            main = [e for e in eph if e["morph"] > 0 or len(eph) == 1][0] if eph else None
            p_eb = sample.loc[star, "period"]
            lc = load_kepler(s["kic"])
            masked = lc["time"][eclipse_mask_from_data(lc["time"], lc["flux"], villanova_ephemeris(s["kic"]))]
        star_kois = kois[kois.kepid == s["kic"]]
        flags = pd.read_csv(root / star / "events.csv").flag
        n_junk = int(flags.isin(["outlier", "step"]).sum())
        for _, c in pd.read_csv(path).iterrows():
            tc = np.array([float(x) for x in str(c.tc).split()])
            row = {"name": star, "kic": s["kic"], "p_eb": p_eb, "n_ok_star": s["n_ok"], "n_bumps_star": s["n_bumps"],
                   **{k: c[k] for k in ("period", "n_events", "n_absent", "n_missing_gap", "depth_ppm", "duration_h",
                                        "snr_min", "oc_max_d", "oc_rms_dur", "tc")}}
            row["ratio"] = c.period / p_eb
            if main is not None:
                ph = ((tc - main["t0"]) / main["period"]) % 1.0
                near = np.minimum(ph, 1 - ph) < 0.06
                if main["sep"] > 0:
                    near |= np.abs(ph - main["sep"]) < 0.06
                row["eclipse_frac"] = near.mean()
                row["phase_r"] = np.abs(np.mean(np.exp(2j * np.pi * ph)))
            else:
                row["eclipse_frac"], row["phase_r"] = np.nan, np.nan
            match = [k for _, k in star_kois.iterrows()
                     if any(abs(c.period / (m * k.koi_period) - 1) < 0.03 or abs(m * c.period / k.koi_period - 1) < 0.03
                            for m in (1, 2, 3))]
            row["koi"] = " ".join(f"{k.kepoi_name}({k.koi_disposition[:4]},{k.koi_period:.2f}d)" for k in match)
            reach = max(0.5, 1.5 * c.duration_h / 24)
            row["mask_frac"] = (np.mean([np.any(np.abs(masked - x) < reach) for x in tc]) if len(masked) else 0.0)
            row["strict"] = c.oc_rms_dur < 0.3
            row["dirty"] = s["n_ok"] - c.n_events > 40      # events outside the chain: a planet with 60 transits is not dirt
            row["n_junk_star"] = n_junk
            row["noisy"] = n_junk > 40
            row["pass"] = ((not eb or row["ratio"] >= 3.5) and not row["eclipse_frac"] >= 0.5 and row["mask_frac"] < 0.5
                           and not row["phase_r"] >= 0.8
                           and not row["dirty"] and not row["noisy"])
            rows.append(row)
    out = pd.DataFrame(rows)
    out["rb_members"], out["rolling_band"] = np.nan, False
    for i in out.index[out["pass"]]:       # flags come from the archive files: only for chains still in play
        tc = np.array([float(x) for x in str(out.at[i, "tc"]).split()])
        n_rb = int(np.sum(rolling_band_frac(load_quality(int(out.at[i, "kic"])), tc) > RB_FRAC))
        out.at[i, "rb_members"] = n_rb
        out.at[i, "rolling_band"] = n_rb >= out.at[i, "n_events"] / 2
    out["pass"] &= ~out["rolling_band"]
    out["season_p"], out["same_season"], out["channel_bound"] = np.nan, False, False
    for i in out.index[out["pass"]]:
        star = out.at[i, "name"]
        lc = load_kepler(int(out.at[i, "kic"]))
        season = lc["quarter"].astype(int) % 4
        ev = pd.read_csv(root / star / "events.csv")
        ev = ev[ev.flag.isin(["ok", "outlier", "step", "weak"])]
        at = lambda x: season[np.searchsorted(lc["time"], x).clip(0, len(season) - 1)]
        cnt = np.bincount(at(ev.tc.fillna(ev.t0_coarse).values), minlength=4)
        share = np.bincount(season, minlength=4) / len(season)
        k = cnt.argmax()
        p = min(1.0, 4 * binom.sf(cnt[k] - 1, cnt.sum(), share[k]))
        tc = np.array([float(x) for x in str(out.at[i, "tc"]).split()])
        same = len(set(at(tc))) == 1
        out.at[i, "season_p"], out.at[i, "same_season"] = p, same
        out.at[i, "channel_bound"] = same and p < 0.01
    out["pass"] &= ~out["channel_bound"]
    out.to_csv(root / "chains_vetted.csv", index=False, float_format="%.5g")
    cand = (out[out["pass"]].sort_values(["n_events", "n_absent", "oc_rms_dur"], ascending=[False, True, True])
            .groupby("name").head(1))
    cand.to_csv(root / "candidates.csv", index=False, float_format="%.5g")
    print(f"{len(stars)} stars, {out.name.nunique()} with chains, {len(out)} chains; "
          f"dirty stars {out[out.dirty].name.nunique()}, noisy {out[out.noisy & ~out.dirty].name.nunique()}, "
          f"rolling band {out[out.rolling_band].name.nunique()}, "
          f"channel-bound {out[out.channel_bound].name.nunique()}; passing stars {cand.name.nunique()}")
    return out, cand


if __name__ == "__main__":
    out, cand = vet(sys.argv[1])
    pd.set_option("display.width", 250)
    pd.set_option("display.max_rows", 200)
    cols = ["name", "p_eb", "period", "ratio", "n_events", "n_absent", "n_missing_gap", "depth_ppm", "duration_h",
            "snr_min", "oc_max_d", "oc_rms_dur", "eclipse_frac", "mask_frac", "phase_r", "n_ok_star", "n_junk_star", "n_bumps_star", "rb_members", "season_p", "koi"]
    print(cand[cols].round(2).to_string(index=False))
    print("\nStrictly periodic chains on stars that are not noisy (any ratio):")
    s = out[out.strict & ~out.noisy].sort_values("n_events", ascending=False).groupby("name").head(1)
    print(s[cols].round(2).to_string(index=False))
