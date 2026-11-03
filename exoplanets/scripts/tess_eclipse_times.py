"""Eclipse (transit) times of a Kepler target in TESS data, on the Kepler time scale.

    .venv/bin/python scripts/tess_eclipse_times.py results/fp_ss_shallow/K06017.01

Reads the Kepler timing results of the target (summary.json: ephemeris and the
fitted eclipse template), downloads its TESS light curves (all pipelines,
cached in data/tess), and times every eclipse with ttv.timing, one light curve
at a time: each has its own exposure time, which the template is integrated
over. Times are converted to BKJD so that the O-C continues the Kepler one.
TESS photometry of a faint Kepler star is often too noisy for single
eclipses, so every light curve (sector) is also timed as one group with a
common offset (ttv.grouped).
Writes <dir>/tess_times.csv (single eclipses) and <dir>/tess_sectors.csv.
"""

import argparse
import json
import sys
import time as clock
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from ttv import BKJD_OFFSET, BTJD_OFFSET
from ttv.lightcurve import _plain, flatten, gap_edge_mask
from ttv.model import TransitTemplate
from ttv.oc import o_minus_c
from ttv.grouped import measure_grouped
from ttv.timing import measure_transit_times

CACHE = ROOT / "data" / "tess"


def search(kic):
    import lightkurve as lk
    for attempt in range(3):
        try:
            return lk.search_lightcurve(f"KIC {kic}", mission="TESS")
        except Exception as exc:                           # MAST is flaky from here
            print(f"search failed ({exc}), retrying")
            clock.sleep(10)
    raise RuntimeError("TESS search failed")


def main(target_dir):
    target_dir = Path(target_dir)
    s = json.loads((target_dir / "summary.json").read_text())
    period, t0, tp = s["period"], s["t0_bkjd"], s["template"]
    duration = tp["duration_hours"] / 24
    result = search(s["kic"])
    print(f"KIC {s['kic']}: {len(result)} TESS light curves")
    rows, sectors = [], []
    for i in range(len(result)):
        item = result[i]
        author, exptime, sector = item.author[0], float(item.exptime[0].value), item.mission[0]
        if author == "TASOC" and exptime > 600:                # same FFIs as QLP, coarser product
            continue
        try:
            lc = item.download(download_dir=str(CACHE), quality_bitmask="default")
        except Exception as exc:
            print(f"{sector} {author}: download failed ({exc})")
            continue
        # QLP's default flux is raw SAP with scattered-light ramps (red noise ~20x white on the
        # eclipse time scale); its detrended column is kspsap_flux (up to sector 55) or det_flux
        for column in ("kspsap_flux", "det_flux"):
            if author == "QLP" and column in lc.colnames:
                lc = lc.select_flux(column)
                break
        lc = lc.remove_nans().normalize()
        time = _plain(lc.time.value) + BTJD_OFFSET - BKJD_OFFSET          # BTJD -> BKJD
        flux = _plain(lc.flux.value)
        good = np.isfinite(time) & np.isfinite(flux)
        time, flux = time[good], flux[good]
        if len(time) < 100:
            continue
        flux_flat = flatten(time, flux, window_days=max(1.0, 4 * duration), cadence=exptime / 86400)
        keep = ~gap_edge_mask(time)
        time, flux, flux_flat = time[keep], flux[keep], flux_flat[keep]
        template = TransitTemplate(period, tp["rp"], tp["a"], tp["b"], exp_time=exptime / 86400)
        times = measure_transit_times(time, flux, flux_flat, template, period, t0, template.duration,
                                      cadence=exptime / 86400)
        times["oc"] = o_minus_c(times.epoch, times.tc, t0, period)
        times["sector"], times["author"], times["exptime"] = sector, author, exptime
        n_ok = int((times.flag == "ok").sum())
        print(f"{sector} {author} {exptime:.0f} s: {len(times)} epochs, {n_ok} ok")
        rows.append(times)

        n_epochs = int((times.flag != "no_data").sum())
        if n_epochs >= 1:
            groups, k, _, _ = measure_grouped(time, flux, flux_flat, template, period, t0, template.duration,
                                              sizes=(n_epochs,), min_groups=1, min_frac_ok=0.0,
                                              cadence=exptime / 86400)
            for g in groups.drop(columns="_curve").to_dict(orient="records"):
                g.update(sector=sector, author=author, exptime=exptime, tc=t0 + period * g["epoch"] + g["offset"])
                sectors.append(g)
                print(f"   whole sector: offset {g['offset'] * 1440:.1f} +- {g['offset_err'] * 1440:.1f} min, "
                      f"dchi2 {g['dchi2']:.0f}, null {g['dchi2_null']:.0f}, flag {g['flag']}")
    out = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
    out.to_csv(target_dir / "tess_times.csv", index=False, float_format="%.6f")
    pd.DataFrame(sectors).to_csv(target_dir / "tess_sectors.csv", index=False, float_format="%.6f")
    print(f"wrote {target_dir / 'tess_times.csv'} and tess_sectors.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("target_dir", help="results directory of the target with summary.json")
    main(parser.parse_args().target_dir)
