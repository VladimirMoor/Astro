"""KOI parameters from the NASA Exoplanet Archive (cumulative table), cached locally."""

import json
from pathlib import Path

from astroquery.ipac.nexsci.nasa_exoplanet_archive import NasaExoplanetArchive

DATA_DIR = Path(__file__).resolve().parent.parent / "data"

COLUMNS = [
    "kepoi_name", "kepid", "kepler_name", "koi_disposition",
    "koi_period", "koi_time0bk", "koi_duration", "koi_depth",
    "koi_ror", "koi_impact", "koi_dor", "koi_kepmag",
]


def get_koi(kepoi_name):
    """Return a dict with KOI parameters. Duration is converted from hours to days."""
    cache = DATA_DIR / "koi" / f"{kepoi_name}.json"
    if cache.exists():
        return json.loads(cache.read_text())

    table = NasaExoplanetArchive.query_criteria(
        table="cumulative", select=",".join(COLUMNS), where=f"kepoi_name='{kepoi_name}'"
    )
    if len(table) == 0:
        raise ValueError(f"{kepoi_name} not found in the cumulative KOI table")
    row = table[0]
    koi = {}
    for col in COLUMNS:
        value = row[col]
        value = getattr(value, "value", value)
        koi[col] = value.item() if hasattr(value, "item") else str(value)
    koi["duration_days"] = koi["koi_duration"] / 24.0

    cache.parent.mkdir(parents=True, exist_ok=True)
    cache.write_text(json.dumps(koi, indent=2))
    return koi
