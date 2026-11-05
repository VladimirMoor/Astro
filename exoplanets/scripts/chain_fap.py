"""False-alarm probability of the best chain of each candidate star (scripts/vet_chains.py).

    .venv/bin/python scripts/chain_fap.py eb_detached [--n 300]

With a tolerance of +-10% of the period per spacing and up to 8 skipped epochs, almost any three
events of a star line up into some chain, so a chain means something only if chance alignments of
that star's own events rarely do as well. The "ok" events of the star are put at random cadences of
its searched (unmasked) data, keeping their depths, durations and S/N, and linked again
(ttv.chains.link_events, missed epochs counted from the data alone). FAP = share of shuffles with a
chain of at least as many events, no more missed covered epochs and an O-C scatter (in durations)
no larger than the candidate chain, scored the same way. Writes results/single_events/<name>/candidates_fap.csv.
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from ttv.chains import link_events  # noqa: E402
from ttv.eclipses import eclipse_mask_from_data, villanova_ephemeris  # noqa: E402
from ttv.lightcurve import load_kepler  # noqa: E402


def score(chains):
    """Chains as (n_events, n_missing_covered, oc_rms_dur) tuples; the real chain to beat is the first."""
    if chains.empty:
        return [(0, 0, np.inf)]
    best = chains.sort_values(["n_events", "n_missing_covered", "oc_rms_dur"], ascending=[False, True, True])
    return [(int(c.n_events), int(c.n_missing_covered), float(c.oc_rms_dur)) for c in best.itertuples()]


def beats(chains, ref):
    """Some chain with at least as many events, no more missed covered epochs and an O-C scatter (in
    durations) no larger: a strictly periodic chain is much rarer by chance than a loose one."""
    return any(n >= ref[0] and miss <= ref[1] and rms <= ref[2] * 1.0001 for n, miss, rms in chains)


def fap(kic, events, period, n, rng, eb=True):
    """FAP of the chain of the given period among the star's "ok" events (eb: mask the binary's eclipses)."""
    lc = load_kepler(kic)
    time = lc["time"]
    mask = (eclipse_mask_from_data(time, lc["flux"], villanova_ephemeris(kic)) if eb
            else np.zeros(len(time), dtype=bool))
    t_used = time[~mask]
    ok = events[events.flag == "ok"].reset_index(drop=True)
    chains = link_events(ok, time=t_used)
    if chains.empty:     # the run counted absent epochs from the S/N series; on data coverage alone the
        return None, np.nan  # chain misses too many covered epochs to be linked at all (e.g. KIC 11454149)
    c = chains.iloc[np.argmin(np.abs(chains.period / period - 1))]
    real = (int(c.n_events), int(c.n_missing_covered), float(c.oc_rms_dur))
    hits = 0
    for _ in range(n):
        fake = ok.copy()
        while True:
            fake["tc"] = np.sort(rng.choice(t_used, len(ok), replace=False))
            if np.all(np.diff(fake.tc) > 1.0):        # real events are never closer than ~1 d (merging)
                break
        hits += beats(score(link_events(fake, time=t_used)), real)
    return real, hits / n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("name")
    ap.add_argument("--n", type=int, default=300)
    args = ap.parse_args()
    root = ROOT / "results" / "single_events" / args.name
    cand = pd.read_csv(root / "candidates.csv")
    rng = np.random.default_rng(1)
    rows = []
    for _, c in cand.iterrows():
        events = pd.read_csv(root / c["name"] / "events.csv")
        real, p = fap(int(c.kic), events, c.period, args.n, rng, eb=bool(np.isfinite(c.p_eb)))
        if real is None:
            print(f"{c['name']}: P={c.period:.1f} not linked on data coverage alone, FAP undefined", flush=True)
            real = (np.nan, np.nan, np.nan)
        else:
            print(f"{c['name']}: P={c.period:.1f} n={real[0]} missing={real[1]} rms={real[2]:.2f} dur ok={c.n_ok_star} "
                  f"FAP={p:.3f}", flush=True)
        rows.append({"name": c["name"], "period": c.period, "n_events": c.n_events, "n_ok_star": c.n_ok_star,
                     "real_n": real[0], "real_missing_covered": real[1], "oc_rms_dur": real[2], "fap": p})
    pd.DataFrame(rows).to_csv(root / "candidates_fap.csv", index=False, float_format="%.4g")


if __name__ == "__main__":
    main()
