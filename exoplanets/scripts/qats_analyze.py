"""Calibration of the smooth QATS search (scripts/qats_search.py) and its injection-recovery.

    .venv/bin/python scripts/qats_analyze.py nokoi_quiet

Noise level per (period, duration): the QATS statistic of bumps (the same search on the flipped
series) across all stars, pooled over neighbouring periods (+-5%, widened until >= 200 values):
median mu and robust sd. Every row gets z = (statistic - mu) / sd.
Stars differ in noise (red noise, residual systematics): the star-max z of dips and of bumps are
correlated (r ~ 0.8). So z is also measured against the star's own bumps: zz = (z - c) / s, with c
the median and c + s the 90th percentile of the star's bump z over all cells.
Threshold: the largest star-max bump zz (and z) over all stars, i.e. about one false alarm in the
sample. Candidates: stars whose best dip zz exceeds it.
Injection trials (results/qats/injection_<name>/trials.jsonl, stage-7 draws one to one): a trial is
recovered when a row in the period cell of the injected period (+-1 grid step) passes the threshold
(the star's own bump scale from the summary of the uninjected search). The traced sequence on the
injected transits (q_on >= 0.5) is reported too; for deep transits the per-transit S/N saturates
at the cap (7) over a broad plateau and the traced times can sit up to ~1.5 d off, at the right period.
Writes results/qats/<name>/analysis/: calibration.csv, stars.csv, candidates.csv, recovery.csv,
recovery_table.md.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
N_PERIODS = 281          # smooth_period_grid(20, 300, 0.05, 1.0): 20, 21, ..., 300 d


def rows_frame(recs, key):
    out = []
    for r in recs:
        a = np.asarray(r[key], float)
        if not len(a):
            continue
        out.append(pd.DataFrame(dict(kic=r["kic"], k=a[:, 0].astype(int), d=a[:, 1], m=a[:, 2].astype(int), s=a[:, 3])))
    return pd.concat(out, ignore_index=True)


def calibrate(B, min_n=200, min_keep=30):
    cal = []
    for d, Bd in B.groupby("d"):
        byk = {k: g.s.values for k, g in Bd.groupby("k")}
        for k in range(N_PERIODS):
            w = max(2, int(0.05 * (20 + k)))
            while True:
                x = np.concatenate([byk.get(j, np.empty(0)) for j in range(k - w, k + w + 1)])
                if len(x) >= min_n or w > 60:
                    break
                w *= 2
            if len(x) < min_keep:
                continue
            med = np.median(x)
            cal.append((k, d, med, 1.4826 * np.median(np.abs(x - med)), len(x), w))
    return pd.DataFrame(cal, columns=["k", "d", "mu", "sd", "n", "half_width"]).set_index(["k", "d"])


def add_z(X, cal, scale=None):
    X = X.join(cal[["mu", "sd"]], on=["k", "d"], how="inner")
    X["z"] = (X.s - X.mu) / X.sd
    if scale is not None:
        X["zz"] = (X.z - X.kic.map(scale.c)) / X.kic.map(scale.s)
    return X


def star_scale(B):
    st = B.groupby("kic").z.agg(c="median", q90=lambda x: np.quantile(x, 0.9))
    st["s"] = (st.q90 - st.c).clip(lower=0.3)
    return st


def md_table(df):
    """Markdown table without the optional tabulate dependency."""
    df = df.reset_index()
    head = "| " + " | ".join(map(str, df.columns)) + " |"
    sep = "|" + "---|" * len(df.columns)
    body = ["| " + " | ".join(str(v) for v in row) + " |" for row in df.itertuples(index=False)]
    return "\n".join([head, sep] + body)


def star_max(X, col):
    return X.loc[X.groupby("kic")[col].idxmax()].set_index("kic")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("name")
    a = ap.parse_args()
    base = ROOT / "results" / "qats" / a.name
    out = base / "analysis"
    out.mkdir(exist_ok=True)
    recs = [json.loads(x) for x in (base / "summary.jsonl").read_text().splitlines() if x.strip()]
    B, D = rows_frame(recs, "bump_rows"), rows_frame(recs, "dip_rows")
    cal = calibrate(B)
    cal.to_csv(out / "calibration.csv")
    B = add_z(B, cal)
    scale = star_scale(B)
    B = add_z(B.drop(columns=["mu", "sd", "z"]), cal, scale)
    D = add_z(D, cal, scale)

    thr = {}
    stars = pd.DataFrame(index=scale.index)
    for col in ("z", "zz"):
        mb, md = star_max(B, col), star_max(D, col)
        thr[col] = float(mb[col].max())
        stars[f"bump_{col}"] = mb[col]
        stars[f"dip_{col}"] = md[col]
        stars[f"dip_{col}_P"] = 20 + md.k
        stars[f"dip_{col}_d"] = md.d
        stars[f"dip_{col}_m"] = md.m
        stars[f"bump_{col}_P"] = 20 + mb.k
        stars[f"bump_{col}_d"] = mb.d
        stars[f"bump_{col}_m"] = mb.m
    stars = stars.join(scale[["c", "s"]])
    stars["n_ok7"] = pd.Series({r["kic"]: r["n_ok7"] for r in recs})
    stars.sort_values("dip_zz", ascending=False).to_csv(out / "stars.csv")
    cand = stars[(stars.dip_zz > thr["zz"]) | (stars.dip_z > thr["z"])].sort_values("dip_zz", ascending=False)
    cand.to_csv(out / "candidates.csv")
    qs = [0.5, 0.9, 0.99, 1.0]
    lines = [f"# QATS {a.name}: {len(recs)} stars", "",
             f"Thresholds (largest star-max bump): z {thr['z']:.2f}, zz {thr['zz']:.2f}", "",
             "| statistic | bumps 50/90/99/100% | dips 50/90/99/100% | dips above |", "|---|---|---|---|"]
    for col in ("z", "zz"):
        lines.append(f"| {col} | {' / '.join(f'{x:.2f}' for x in np.quantile(stars[f'bump_{col}'], qs))} | "
                     f"{' / '.join(f'{x:.2f}' for x in np.quantile(stars[f'dip_{col}'].dropna(), qs))} | "
                     f"{int((stars[f'dip_{col}'] > thr[col]).sum())} |")
    lines += ["", f"Candidates (dip above either threshold): {len(cand)}", ""]
    if len(cand):
        lines.append(cand[["dip_zz", "dip_zz_P", "dip_zz_d", "dip_zz_m", "dip_z", "dip_z_P", "bump_zz", "n_ok7"]]
                     .round(2).pipe(md_table))

    # injection-recovery
    tpath = ROOT / "results" / "qats" / f"injection_{a.name}" / "trials.jsonl"
    s7path = ROOT / "results" / "single_events" / f"injection_{a.name}" / "trials.csv"
    if tpath.exists():
        T = [json.loads(x) for x in tpath.read_text().splitlines() if x.strip()]
        T = [t for t in T if t.get("rows")]
        s7 = pd.read_csv(s7path).set_index("trial") if s7path.exists() else None
        rec = []
        for t in T:
            X = pd.DataFrame(np.asarray(t["rows"], float), columns=["k", "d", "m", "s"]).assign(kic=t["kic"])
            X["k"] = X.k.astype(int)
            kt = int(round(t["period"] - 20))
            X = add_z(X[(X.k - kt).abs() <= 1], cal, scale if t["kic"] in scale.index else None)
            rec.append(dict(trial=t["trial"], kic=t["kic"], rp_earth=t["rp_earth"], period=t["period"],
                            ttv_amp_d=t["ttv_amp_d"], duration_h=t["duration_h"], n_transits=t["n_transits"],
                            z=X.z.max() if len(X) else np.nan,
                            zz=X.zz.max() if "zz" in X and len(X) else np.nan,
                            q_on=t.get("q_on", np.nan),
                            chain=bool(s7.recovered.get(t["trial"], False)) if s7 is not None else np.nan))
        R = pd.DataFrame(rec)
        R["has_scale"] = R.zz.notna()
        R["qats_z"] = R.z > thr["z"]
        R["qats_zz"] = R.zz > thr["zz"]
        R.to_csv(out / "recovery.csv", index=False)
        R["Rp"] = pd.cut(R.rp_earth, [0, 1, 2, 3, 4, 6, 10, 30])
        S = R[R.has_scale]
        g = S.groupby("Rp", observed=True)
        tab = pd.concat([g.size().rename("trials"), g.chain.mean().rename("chain search"),
                         g.qats_zz.mean().rename("QATS zz"), g.qats_z.mean().rename("QATS z"),
                         g.apply(lambda x: (x.chain | x.qats_zz).mean(), include_groups=False).rename("chain or QATS zz")],
                        axis=1).round(2)
        lines += ["", f"## Injection-recovery ({len(S)} trials whose star has its own bump scale, of {len(R)})", "",
                  md_table(tab), "",
                  f"QATS zz finds that the chain search misses: {int((S.qats_zz & ~S.chain).sum())}; "
                  f"chain finds that QATS zz misses: {int((S.chain & ~S.qats_zz).sum())}"]
    text = "\n".join(lines) + "\n"
    (out / "summary.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
