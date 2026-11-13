"""Positive control for the K2 young-brown-dwarf search (scripts/k2_young_bd.py): known young
eclipsing binaries in Upper Sco, observed in K2 C2, run through the same loading, cleaning and BLS.

    .venv/bin/python scripts/k2_young_bd_control.py

Three versions of each light curve:
- PDCSAP with SAP_QUALITY = 0;
- EVEREST with its QUALITY = 0 ("strict", what EVEREST recommends);
- EVEREST with QUALITY = 0 except EVEREST's own outlier bit (the search's choice).
For each: the BLS period, depth and S/N, and the fraction of in-eclipse cadences (BLS solution
of the PDCSAP run, or the literature period) that survive the cadence mask and the cleaning.
"""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import k2_young_bd as k  # noqa: E402

# EPIC, campaign, name, literature period (d)
CONTROLS = [
    ("203710387", 2, "USco EB, M4.5+M5 (Lodieu et al. 2015; David et al. 2016)", 2.809),
    ("203868608", 2, "USco EB in a triple (David et al. 2016)", 4.541),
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
    res = k.bls(t, r, sig)
    return t, f, r, res


def main():
    for epic, c, name, p_lit in CONTROLS:
        for s in ("pdcsap", "everest"):
            if not k.lc_path(epic, c, s).exists():
                k.download(epic, c, s)
        print(f"\nEPIC {epic} C{c}: {name}, P = {p_lit} d")
        ref = None
        for label, s, strict in [("PDCSAP", "pdcsap", False), ("EVEREST strict", "everest", True),
                                 ("EVEREST, outlier bit ignored", "everest", False)]:
            t, f, r, res = run(epic, c, s, strict)
            if ref is None:  # eclipse ephemeris from the PDCSAP run
                ref = (res["bls_p"], res["bls_t0"], res["bls_dur_h"] / 24)
            P, t0, dur = ref
            ph = np.abs(((t - t0 + P / 2) % P) - P / 2)
            ine = ph < dur / 2
            n_in = int(ine.sum())
            print(f"  {label:30s} BLS P {res['bls_p']:.4f} d  depth {res['bls_depth']:.3f}  "
                  f"S/N {res['bls_snr']:.1f}  N_tr {res['bls_ntr']}; in-eclipse cadences kept "
                  f"after mask: {int(np.isfinite(f[ine]).sum())}/{n_in}, after cleaning: "
                  f"{int(np.isfinite(r[ine]).sum())}/{n_in}")


if __name__ == "__main__":
    main()
