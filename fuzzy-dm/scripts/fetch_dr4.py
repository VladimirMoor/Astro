"""Звёзды Gaia DR4 (GaiaSource) в круге вокруг сфероидального карлика, из массового хранилища на CDN.

Запуск (нужен pyarrow): <python с pyarrow> scripts/fetch_dr4.py [Fornax Sculptor Draco UrsaMinor]
Результат: data/dr4/<галактика>.npz — все источники в радиусе R_SEL с пятипараметрической или более полной астрометрией.
"""
import pathlib
import sys
import time

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from gaia_bulk import ang2pix_nest, file_index, region_digits  # noqa: E402
from galaxies import GAL  # noqa: E402

COLS = ["source_id", "ra", "dec", "parallax", "parallax_error", "pmra", "pmra_error", "pmdec", "pmdec_error",
        "pmra_pmdec_corr", "astrometric_params", "unreliable_astrometry", "astrometric_gof_al",
        "visibility_periods_used", "ipd_gof_harmonic_amplitude", "ipd_frac_multi_peak", "ruwe",
        "astrometric_excess_noise", "phot_g_mean_mag", "bp_rp", "phot_bp_mean_mag", "phot_rp_mean_mag",
        "radial_velocity", "radial_velocity_error", "phot_variable_flag", "blended",
        "classprob_dsc_combmod_quasar", "classprob_dsc_combmod_galaxy", "ebpminrp"]
OUT = ROOT / "data" / "dr4"


def s3():
    from pyarrow import fs
    return fs.S3FileSystem(anonymous=True, endpoint_override="https://gaia-dr4.eu-1.cdn77-storage.com",
                           region="eu-1", connect_timeout=30, request_timeout=300)


def read_retry(fsys, path, tries=6):
    import pyarrow.parquet as pq
    for k in range(tries):
        try:
            return pq.read_table(fsys.open_input_file(path), columns=COLS)
        except OSError as e:
            if k == tries - 1:
                raise
            print(f"  retry {k + 1}: {str(e)[:80]}", flush=True)
            time.sleep(20 * (k + 1))


def regions_in_circle(ra0, dec0, rad, index):
    regs = {p.split("region=")[1].split("/")[0] for p, _ in index}
    found = set()
    for r in np.linspace(0, rad * 1.05, 25):
        for phi in np.linspace(0, 2 * np.pi, max(1, int(60 * r / rad) + 1), endpoint=False):
            dec = dec0 + r * np.sin(phi)
            ra = ra0 + r * np.cos(phi) / np.cos(np.radians(dec))
            full = region_digits(ang2pix_nest(12, ra % 360, dec))
            found |= {g for g in regs if full.startswith(g)}
    return sorted(found)


def fetch(name):
    import pyarrow as pa
    g = GAL[name]
    index = file_index("GaiaSource")
    regs = regions_in_circle(g["ra"], g["dec"], g["r_sel"], index)
    files = [(f"Gaia/gdr4/GaiaSource/{p}", s) for p, s in index if p.split("region=")[1].split("/")[0] in regs]
    print(f"{name}: regions {regs}, {len(files)} files, {sum(s for _, s in files) / 1e6:.0f} MB", flush=True)
    fsys = s3()
    parts = []
    for p, s in files:
        t = read_retry(fsys, p)
        ra, dec = t["ra"].to_numpy(), t["dec"].to_numpy()
        cosd = (np.sin(np.radians(dec)) * np.sin(np.radians(g["dec"])) +
                np.cos(np.radians(dec)) * np.cos(np.radians(g["dec"])) * np.cos(np.radians(ra - g["ra"])))
        keep = cosd > np.cos(np.radians(g["r_sel"]))
        t = t.filter(pa.array(keep))
        parts.append({c: t[c].to_numpy(zero_copy_only=False) for c in COLS})
        print(f"  {p.rsplit('/', 1)[-1]} {s / 1e6:.0f} MB -> {keep.sum()} in circle", flush=True)
    d = {c: np.concatenate([q[c] for q in parts]) for c in COLS}
    OUT.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(OUT / f"{name}.npz", **d)
    print(f"{name}: {len(d['source_id'])} sources saved", flush=True)


if __name__ == "__main__":
    for n in sys.argv[1:] or list(GAL):
        fetch(n)
