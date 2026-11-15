"""Trace back the QATS sequences behind the dip excess, for vetting.

    .venv/bin/python scripts/qats_vet.py nokoi_quiet [--zz 5.5] [--controls 40] [--workers 2]

Targets (from results/qats/<name>/analysis/stars.csv, written by qats_analyze.py):
  dip      every star whose best star-normalised dip zz exceeds --zz, at that (period, duration, M);
  bump     every star whose best bump zz exceeds --zz (the same on the flipped series: noise);
  control  --controls random other stars at their best dip cell (ordinary noise maxima).
For each target the smooth QATS sequence is traced back (ttv.qats.smooth_sequence) on the same
prepared series as the search: transit times, per-transit S/N (sign applied, so bumps are positive)
and whether there are data. One JSON line per target in results/qats/<name>/vet/sequences.jsonl
(resumable).

    .venv/bin/python scripts/qats_vet.py nokoi_quiet --report

compares the groups: the number of transits with data n, the statistic S/sqrt(n), the share of the
strongest transit (top1), the statistic without the two strongest transits (loo2), the strongest
per-transit S/N (capped at 7, so 7 means a strong single dip), the scatter of the times about a
straight line, and crowding: how many other stars have a transit (S/N >= 2) of their best sequence in
the search summary within +-0.25 d of each transit with S/N >= 2 (spacecraft systematics hit many
stars at once). Writes vet/vet.csv and vet/vet.md.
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


def trace(args):
    kic, rho, eb, targets = args
    from qats_search import star_prep
    from ttv import qats
    try:
        prep = qats.thin(star_prep(kic, rho, eb)[0], 2)
        out = []
        for t in targets:
            sign = 1.0 if t["kind"] != "bump" else -1.0
            res = qats.smooth_sequence(prep, float(t["P"]), float(t["d"]), int(t["m"]), sign=sign, max_bytes=1.5e9)
            if res is None:
                out.append(dict(t, error="too much memory for the trace back"))
                continue
            times, s, has = res
            out.append(dict(t, times=[round(float(x), 4) for x in times], snr=[round(float(x), 2) for x in s],
                            has=[bool(x) for x in has]))
        return out
    except Exception as exc:                                     # noqa: BLE001
        return [dict(t, error=repr(exc)[:200]) for t in targets]


def report(name):
    base = ROOT / "results" / "qats" / name
    T, K = [], []
    for line in (base / "summary.jsonl").read_text().splitlines():
        r = json.loads(line)
        q = r.get("sequence")
        if q:
            t, s, h = (np.asarray(q[k]) for k in ("times", "snr", "has"))
            keep = h & (s >= 2)
            T += list(t[keep]); K += [r["kic"]] * int(keep.sum())
    order = np.argsort(T)
    rt, rk = np.asarray(T)[order], np.asarray(K)[order]
    rows = []
    for x in map(json.loads, (base / "vet" / "sequences.jsonl").read_text().splitlines()):
        if "times" not in x:
            continue
        t, s, h = (np.asarray(x[k]) for k in ("times", "snr", "has"))
        n_all = np.arange(len(t))
        A = np.vstack([np.ones(len(t)), n_all]).T
        coef = np.linalg.lstsq(A, t, rcond=None)[0]
        t, s = t[h], s[h]
        srt = np.sort(s)[::-1]
        S = s.sum()
        big = s >= 2
        crowd = [int(np.sum(rk[slice(*np.searchsorted(rt, [ti - 0.25, ti + 0.25]))] != x["kic"])) for ti in t[big]]
        rows.append(dict(kic=x["kic"], kind=x["kind"], zz=x["zz"], P=x["P"], P_fit=coef[1], d=x["d"], n=len(s),
                         stat=S / np.sqrt(len(s)), top1=srt[0] / S, loo2=(S - srt[:2].sum()) / np.sqrt(max(len(s) - 2, 1)),
                         n_ge2=int(big.sum()), max_s=srt[0], oc_rms_d=float(np.std(x["times"] - A @ coef)),
                         crowd=float(np.mean(crowd)) if crowd else np.nan))
    R = pd.DataFrame(rows).round(3)
    R.to_csv(base / "vet" / "vet.csv", index=False)
    R["n>=10"] = R.n >= 10
    cols = ["n", "stat", "top1", "loo2", "max_s", "oc_rms_d", "crowd"]
    g = R.groupby(["kind", "n>=10"])
    tab = pd.concat([g.size().rename("targets"), g[cols].median().round(2)], axis=1).reset_index()
    lines = ["# Vetting of the QATS dip excess", "", f"Crowding expected at a random time: "
             f"{len(rt) / (rt.max() - rt.min()) * 0.5:.1f} other stars within +-0.25 d", "",
             "Medians per group:", "", "| " + " | ".join(tab.columns) + " |", "|" + "---|" * len(tab.columns)]
    lines += ["| " + " | ".join(str(v) for v in row) + " |" for row in tab.itertuples(index=False)]
    lines += ["", f"Strong single dip (max per-transit S/N >= 6): dips {(R[R.kind == 'dip'].max_s >= 6).mean():.0%}, "
              f"bumps {(R[R.kind == 'bump'].max_s >= 6).mean():.0%}, controls {(R[R.kind == 'control'].max_s >= 6).mean():.0%}"]
    top = R[R.kind == "dip"].sort_values("loo2", ascending=False).head(10)
    lines += ["", "Dips with the largest statistic without their two strongest transits:", "",
              "| kic | zz | P_fit | d | n | stat | loo2 | top1 | max_s | oc_rms_d | crowd |", "|" + "---|" * 11]
    lines += [f"| {r.kic} | {r.zz} | {r.P_fit:.3f} | {r.d} | {r.n} | {r.stat} | {r.loo2} | {r.top1} | {r.max_s} | "
              f"{r.oc_rms_d} | {r.crowd} |" for r in top.itertuples()]
    lines += ["", f"Largest loo2 among bumps and controls: {R[R.kind != 'dip'].loo2.max()}"]
    text = "\n".join(lines) + "\n"
    (base / "vet" / "vet.md").write_text(text)
    print(text)


def main():
    from qats_search import rho_of
    ap = argparse.ArgumentParser()
    ap.add_argument("name"); ap.add_argument("--zz", type=float, default=5.5)
    ap.add_argument("--controls", type=int, default=40); ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--report", action="store_true")
    a = ap.parse_args()
    if a.report:
        report(a.name)
        return
    S = pd.read_csv(ROOT / "results" / "qats" / a.name / "analysis" / "stars.csv", index_col=0)
    sample = pd.read_csv(ROOT / "samples" / f"{a.name}.csv").drop_duplicates("kic").set_index("kic")
    targets = []
    for kic, r in S[S.dip_zz > a.zz].iterrows():
        targets.append(dict(kic=int(kic), kind="dip", P=r.dip_zz_P, d=r.dip_zz_d, m=int(r.dip_zz_m), zz=r.dip_zz))
    for kic, r in S[S.bump_zz > a.zz].iterrows():
        targets.append(dict(kic=int(kic), kind="bump", P=r.bump_zz_P, d=r.bump_zz_d, m=int(r.bump_zz_m), zz=r.bump_zz))
    rest = S[(S.dip_zz <= a.zz) & (S.bump_zz <= a.zz)].sample(a.controls, random_state=1)
    for kic, r in rest.iterrows():
        targets.append(dict(kic=int(kic), kind="control", P=r.dip_zz_P, d=r.dip_zz_d, m=int(r.dip_zz_m), zz=r.dip_zz))
    out = ROOT / "results" / "qats" / a.name / "vet"
    out.mkdir(exist_ok=True)
    path = out / "sequences.jsonl"
    done = set()
    if path.exists():
        done = {(x["kic"], x["kind"]) for x in map(json.loads, path.read_text().splitlines()) if "times" in x}
    by_star = {}
    for t in targets:
        if (t["kic"], t["kind"]) not in done:
            by_star.setdefault(t["kic"], []).append(t)
    jobs = [(k, rho_of(sample.loc[k]), bool(sample.loc[k].get("eb", 0)), ts) for k, ts in by_star.items()]
    print(f"{sum(len(j[3]) for j in jobs)} targets on {len(jobs)} stars to trace ({len(done)} done)", flush=True)
    with ProcessPoolExecutor(a.workers) as ex, open(path, "a") as fh:
        futs = [ex.submit(trace, j) for j in jobs]
        for i, fu in enumerate(as_completed(futs), 1):
            for row in fu.result():
                fh.write(json.dumps(row, default=float) + "\n")
            fh.flush()
            if i % 10 == 0:
                print(f"{i}/{len(jobs)}", flush=True)


if __name__ == "__main__":
    main()
