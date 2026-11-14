"""Positive control for the K2 young-brown-dwarf search (scripts/k2_young_bd.py): known young
eclipsing binaries (deep eclipses) and transiting planets (shallow transits on spotted stars) in
Upper Sco (C2) and Taurus (C4), run through the same loading, cleaning and BLS.

    .venv/bin/python scripts/k2_young_bd_control.py

Three versions of each light curve:
- PDCSAP with SAP_QUALITY = 0;
- EVEREST with its QUALITY = 0 ("strict", what EVEREST recommends);
- EVEREST with QUALITY = 0 except EVEREST's own outlier bit (the search's choice).
For each: the period, depth and S/N of every pass of the iterated BLS (1-40 d, as in the search),
and the fraction of in-eclipse cadences (first pass that matches a literature period) that
survive the cadence mask and the cleaning.
"""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import k2_young_bd as k  # noqa: E402

# EPIC, campaign, name, literature periods (d)
CONTROLS = [
    # period from the eclipse times in these data (eclipses every 1.4046 d, alternating);
    # Lodieu et al. 2015 quote 2.88 d, which the eclipse times exclude
    ("203710387", 2, "USco EB, M4.5+M5 (Lodieu et al. 2015; David et al. 2016)", [2.809]),
    ("203868608", 2, "USco EB in a hierarchical multiple (David et al. 2016)", [4.541]),
    # real young planets: shallow transits on spotted, fast-varying stars
    ("205117205", 2, "K2-33 b, USco M3, P_rot ~6.3 d (David et al. 2016b; Mann et al. 2016)",
     [5.425]),
    ("210818897", 4, "V1298 Tau c, d, b (David et al. 2019)", [8.25, 12.40, 24.14]),
]


def run(epic, c, source, strict=False):
    keep = k.EVEREST_OUTLIER
    if strict:
        k.EVEREST_OUTLIER = 0
    try:
        t, f, _, _ = k.load(epic, c, source)
    finally:
        k.EVEREST_OUTLIER = keep
    r, prot, _ = k.clean(t, f)
    nz = k.noise(r)[1]
    sig = np.array([x[0] for x in nz])
    return t, f, r, list(k.bls_passes(t, r, sig))


def matches(P, p_lit):
    return any(abs(P / (p * m) - 1) < 0.01 for p in p_lit for m in (0.5, 1, 2))


def main():
    for epic, c, name, p_lit in CONTROLS:
        for s in ("pdcsap", "everest"):
            if not k.lc_path(epic, c, s).exists():
                k.download(epic, c, s)
        print(f"\nEPIC {epic} C{c}: {name}, P = {', '.join(map(str, p_lit))} d")
        runs = [(label, *run(epic, c, s, strict)) for label, s, strict in
                [("PDCSAP", "pdcsap", False), ("EVEREST strict", "everest", True),
                 ("EVEREST, outlier bit ignored", "everest", False)]]
        # eclipse/transit ephemeris: the first pass at a literature period (else at P/2 or 2P),
        # in the order of the runs
        cands = [ps for _, _, _, _, passes in runs for ps in passes if matches(ps["p"], p_lit)]
        cands.sort(key=lambda ps: not any(abs(ps["p"] / p - 1) < 0.01 for p in p_lit))
        ref = (cands[0]["p"], cands[0]["t0"], cands[0]["dur_h"] / 24) if cands else None
        for label, t, f, r, passes in runs:
            print(f"  {label}:")
            for i, ps in enumerate(passes, 1):
                print(f"    pass {i}: BLS P {ps['p']:.4f} d "
                      f"({'matches' if matches(ps['p'], p_lit) else 'no match'})  depth "
                      f"{ps['depth']:.4f}  S/N {ps['snr']:.1f}  N_tr {ps['ntr']}")
            if ref is not None:
                P, t0, dur = ref
                ine = np.abs(((t - t0 + P / 2) % P) - P / 2) < dur / 2
                n_in = int(ine.sum())
                print(f"    in-eclipse cadences kept after mask: "
                      f"{int(np.isfinite(f[ine]).sum())}/{n_in}, after cleaning: "
                      f"{int(np.isfinite(r[ine]).sum())}/{n_in}")


if __name__ == "__main__":
    main()
