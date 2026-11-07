"""Injection-recovery of the smooth QATS search (scripts/qats_search.py), drawn as stage 7.

    .venv/bin/python scripts/inject_qats.py nokoi_quiet --n 600 --workers 4

Trials are drawn exactly as scripts/inject_chains.py (same seed, same star, period, depth,
impact parameter, duration and sinusoidal TTV), keeping only P <= 300 d (the QATS range), so
trial i here is trial i of the stage-7 run and the two searches can be compared one to one.
Each trial runs qats_search.run_star on the injected light curve with focus on the injected
period and stores: the best statistic within the period window around it (any duration), its
period, duration and M, the share of the traced sequence on injected transits (within half a
duration + 0.05 d), and all (period, duration, statistic) rows within +-5% of the injected
period, so that the per-(period, duration) threshold of the calibration can be applied later.
One row per trial in results/qats/injection_<name>/trials.jsonl (resumable).
"""
import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))


def trial(p, rho):
    from inject_chains import transit_times
    from qats_search import run_star
    tn = transit_times(p)
    inj = dict(times=tn, depth_ppm=p["depth_ppm"], duration_h=p["duration_h"], b=p["b"])
    r = run_star(p["kic"], rho, injection=inj, focus=p["period"], detail=False)
    out = dict(p, n_transits=len(tn))
    f = r.get("focus")
    if f:
        ts = np.asarray(f["times"], float)
        win = p["duration_h"] / 48 + 0.05
        on = float(np.mean(np.abs(ts[:, None] - tn[None, :]).min(axis=1) < win)) if len(ts) else np.nan
        out.update(q_period=f["period"], q_duration_h=f["duration_h"], q_m=f["m"], q_snr=f["snr"], q_on=on,
                   q_bump_near=f["bump_near"])
    P = np.asarray(r["periods"])
    near = [i for i, x in enumerate(P) if abs(x - p["period"]) <= max(1.0, 0.05 * p["period"])]
    out["rows"] = [x for x in r["dip_rows"] if x[0] in near]
    out["star_best"] = r["best"]
    return out


def work(args):
    p, rho = args
    try:
        return trial(p, rho), None
    except Exception as exc:                                     # noqa: BLE001
        return dict(p, error=repr(exc)[:200]), repr(exc)


def main():
    from inject_chains import draw
    from qats_search import rho_of
    ap = argparse.ArgumentParser()
    ap.add_argument("name"); ap.add_argument("--n", type=int, default=600)
    ap.add_argument("--workers", type=int, default=4); ap.add_argument("--seed", type=int, default=7)
    a = ap.parse_args()
    stars = pd.read_csv(ROOT / "samples" / f"{a.name}.csv").drop_duplicates("kic").reset_index(drop=True)
    rho = {int(r.kic): rho_of(r) for _, r in stars.iterrows()}
    out = ROOT / "results" / "qats" / f"injection_{a.name}"
    out.mkdir(parents=True, exist_ok=True)
    path = out / "trials.jsonl"
    done = {json.loads(x)["trial"] for x in path.read_text().splitlines() if x.strip()} if path.exists() else set()
    todo = []
    i = 0
    while len(todo) + len(done) < a.n:
        p = draw(i, stars, a.seed)
        i += 1
        if p["period"] <= 300 and p["trial"] not in done:
            todo.append(p)
    print(f"{len(todo)} trials to run ({len(done)} done)", flush=True)
    with ProcessPoolExecutor(a.workers) as pool, open(path, "a") as fh:
        futs = [pool.submit(work, (p, rho[p["kic"]])) for p in todo]
        for k, fu in enumerate(as_completed(futs), 1):
            row, err = fu.result()
            fh.write(json.dumps(row, default=float) + "\n"); fh.flush()
            if err or k % 25 == 0:
                print(f"[{k}/{len(todo)}] trial {row['trial']} {'ERROR ' + err if err else ''}", flush=True)


if __name__ == "__main__":
    main()
