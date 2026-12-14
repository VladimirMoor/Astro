"""Pull the faint end of the 100 pc Gaia sample (DR3 and DR4) for a mirror-star search.

Selection is deliberately loose (M_G > 14, parallax > 10 mas, parallax_over_error > 5);
the Howe et al. (2022) cuts and new cuts are applied later, offline.
"""
import os, sys, time, pyvo
from astropy.table import Table

TAP = pyvo.dal.TAPService("https://gea.esac.esa.int/tap-server/tap")

Q = {
"dr3": """
SELECT source_id, ra, dec, parallax, parallax_error, parallax_over_error, pmra, pmdec,
       phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp,
       phot_bp_mean_flux_over_error, phot_rp_mean_flux_over_error, phot_bp_rp_excess_factor,
       astrometric_excess_noise, ruwe, visibility_periods_used, ipd_frac_multi_peak
FROM gaiadr3.gaia_source
WHERE parallax > 10 AND parallax_over_error > 5
  AND parallax * POWER(10, (phot_g_mean_mag - 24) / 5.0) > 1  -- M_G > 14, log-free
""",
"dr4": """
SELECT source_id, ra, dec, parallax, parallax_error, parallax_over_error, pmra, pmdec,
       phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp,
       phot_bp_mean_flux_over_error, phot_rp_mean_flux_over_error,
       astrometric_excess_noise, ruwe, visibility_periods_used, ipd_frac_multi_peak,
       blended, unreliable_astrometry, unreliable_g_photometry, phot_variable_flag,
       classprob_dsc_combmod_star, teff, logg
FROM gaiadr4.gaia_source
WHERE parallax > 10 AND parallax_over_error > 5
  AND parallax * POWER(10, (phot_g_mean_mag - 24) / 5.0) > 1  -- M_G > 14, log-free
""",
}

# Anonymous archive jobs are capped at 60 s, so scan the sky in source_id (HEALPix) chunks.
from astropy.table import vstack
from concurrent.futures import ThreadPoolExecutor
SID_MAX = 12 * 4**12 * 2**35  # level-12 HEALPix pixels << 35
NCHUNK = int(__import__("os").environ.get("NCHUNK", 256))

def run(q, tries=6):
    err = None
    for k in range(tries):
        try:
            job = TAP.submit_job(q, maxrec=2_000_000)
            job.run()
            while job.phase in ("PENDING", "QUEUED", "EXECUTING"):
                time.sleep(3)
            if job.phase == "COMPLETED":
                return job.fetch_result().to_table()
            err = job.phase
        except Exception as e:  # dropped connections happen; retry
            err = repr(e)
        time.sleep(5 * (k + 1))
    raise RuntimeError(f"chunk failed: {err}")

def run_range(rel, a, b, depth=0):
    """Query one source_id range; if it keeps timing out, split it into 4 and recurse."""
    try:
        return run(Q[rel] + f" AND source_id >= {a} AND source_id < {b}", tries=3 if depth < 3 else 6)
    except RuntimeError:
        if depth >= 3:
            raise
        e = [a + (b - a) * k // 4 for k in range(5)]
        parts = [run_range(rel, x, y, depth + 1) for x, y in zip(e[:-1], e[1:])]
        parts = [p for p in parts if len(p)]
        return vstack(parts) if parts else Table()

def run_chunk(args):
    rel, i, a, b = args
    f = f"data/chunks/{rel}_{i:04d}.fits"
    if os.path.exists(f):
        return Table.read(f)
    t = run_range(rel, a, b)
    for c in t.colnames:  # string columns can come back as object dtype; FITS needs fixed width
        if t[c].dtype.kind in "OU":
            t[c] = [str(x) for x in t[c]]
            t[c] = t[c].astype("U16")
    t.write(f, overwrite=True)
    return t

if __name__ == "__main__":
    os.makedirs("data/chunks", exist_ok=True)
    for rel in sys.argv[1:] or ["dr3", "dr4"]:
        edges = [SID_MAX * i // NCHUNK for i in range(NCHUNK + 1)]
        jobs = [(rel, i, a, b) for i, (a, b) in enumerate(zip(edges[:-1], edges[1:]))]
        with ThreadPoolExecutor(int(os.environ.get("THREADS", 2))) as ex:
            parts = list(ex.map(run_chunk, jobs))
        parts = [p for p in parts if len(p)]
        for p in parts:  # string columns come back with per-chunk widths / object dtype
            for c in p.colnames:
                if p[c].dtype.kind in "OU":
                    p[c] = p[c].astype("U16")
        t = vstack(parts)
        t.write(f"data/gaia_{rel}_100pc_faint.fits", overwrite=True)
        print(rel, len(t), "rows", flush=True)
