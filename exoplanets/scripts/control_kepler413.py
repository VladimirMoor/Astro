"""Positive control for day-scale timing anomalies: circumbinary planet Kepler-413 b.

    .venv/bin/python scripts/control_kepler413.py

The host KIC 12351927 is an eclipsing binary (P = 10.116 d) listed only as
KOI-7522.01 FALSE POSITIVE; the planet itself was never a KOI. Its transits
shift by days, change duration and stop for ~800 days due to precession.

Inputs, all from Kostov et al. 2014 (ApJ 784, 14; arXiv:1401.7275):
binary ephemeris (their Table 1) and published planet mid-times (their
last table) for comparison. Planet period and epoch are the Exoplanet
Archive values, independent of that table.
"""

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

from measure_oc import run_target
from ttv import BKJD_OFFSET
from ttv.eclipses import eclipse_mask
from ttv.model import TransitTemplate

KIC = 12351927
EB_PERIOD = 10.116146
EB_PRIMARY = 2454972.981520 - BKJD_OFFSET
EB_SECONDARY = 2454977.999 - BKJD_OFFSET

PLANET_PERIOD = 66.262                       # Exoplanet Archive (pscomppars)
PLANET_T0 = 2455096.64 - BKJD_OFFSET
PLANET_RP = 0.0514

# Kostov et al. 2014, mid-transit times in BJD - 2455000 and their errors (days)
PUBLISHED = np.array([
    (-4.3799, 0.0019), (62.3363, 0.0018), (125.0938, 0.0033), (963.1529, 0.0045),
    (1026.1544, 0.0037), (1092.3978, 0.0075), (1156.2889, 0.0057), (1219.5674, 0.0084),
])
PUBLISHED_BKJD = PUBLISHED[:, 0] + 2455000.0 - BKJD_OFFSET


def main():
    # Duration ~0.15 d (published range 0.09-0.36 d); a/R* chosen to match it at b = 0.5.
    template = TransitTemplate(PLANET_PERIOD, PLANET_RP, a=120.0, b=0.5)
    duration = template.duration
    print(f"initial template duration {duration * 24:.2f} h")

    out = ROOT / "results" / "Kepler-413b"
    times, summary = run_target(
        "Kepler-413 b", KIC, PLANET_PERIOD, PLANET_T0, duration, template, out,
        drop=lambda t: eclipse_mask(t, EB_PERIOD, EB_PRIMARY, EB_SECONDARY, half_width=0.15),
        reference=PUBLISHED_BKJD, title="Kepler-413 b (circumbinary)",
    )

    # Every window's best candidate, whatever its flag: a published transit counts as
    # "located" if the best candidate sits on it, and as "detected" if it is also flagged ok.
    found = times[np.isfinite(times.tc)]
    rows = []
    for (t_pub, err_pub), t_pub_bkjd in zip(PUBLISHED, PUBLISHED_BKJD):
        nearest = found.iloc[np.argmin(np.abs(found.tc.values - t_pub_bkjd))]
        diff = nearest.tc - t_pub_bkjd
        if abs(diff) > 0.5:
            rows.append({"published_bkjd": t_pub_bkjd, "located": False})
            continue
        rows.append({"published_bkjd": t_pub_bkjd, "located": True, "flag": nearest.flag,
                     "measured_bkjd": nearest.tc, "diff_minutes": diff * 1440,
                     "diff_sigma": diff / np.hypot(nearest.tc_err, err_pub), "dchi2": nearest.dchi2})
    good = times[times.flag == "ok"]
    false_alarms = [tc for tc in good.tc if min(abs(tc - PUBLISHED_BKJD)) > 0.5]

    comparison = {"published": rows,
                  "located": int(sum(r["located"] for r in rows)),
                  "detected_ok": int(sum(r.get("flag") == "ok" for r in rows)),
                  "false_alarms_ok_bkjd": false_alarms,
                  "rejected_as_step_bkjd": times.tc[times.flag == "step"].tolist()}
    summary["comparison_with_kostov2014"] = comparison
    (out / "summary.json").write_text(json.dumps(summary, indent=2, default=float))

    print(json.dumps(summary, indent=2, default=float))
    print(times[["epoch", "t_pred", "tc", "tc_err", "depth", "stretch", "dchi2", "dchi2_step", "dchi2_coarse", "dchi2_null", "flag", "oc"]]
          .to_string(float_format=lambda x: f"{x:.3f}"))


if __name__ == "__main__":
    main()
