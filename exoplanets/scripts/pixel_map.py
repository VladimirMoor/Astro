"""Where on the detector is the light lost in a dip? Difference image against the star image.

    .venv/bin/python scripts/pixel_map.py <out.png> <kic> <tc_bkjd> <duration_h> [<kic> <tc> <dur> ...]

For every pixel of the target pixel file: a quadratic baseline from data more than 0.1 d
outside the dip (+-0.6 or +-1 d window, as scripts/pixel_share.py), the flux lost in the
central half of the dip (e-/s) and its error from the out-of-dip scatter.
If the dip is on the target, the lost-flux image is the star image times the fractional
depth. The fit "lost = alpha * star image" over the aperture pixels and the 1-pixel ring
around it gives alpha (the depth) and chi2; p is the chance of a larger chi2 for a dip on
the target. Also printed: the flux-weighted centroid of the lost light minus that of the
star (pixels), and the Gaia DR3 sources within 20 arcsec (ESA archive) drawn on the image.
Source position: the star image shifted by (dx, dy) on a 0.05-pix grid (cubic spline) and
scaled is fitted to the lost light; errors are inflated so that the best fit has a reduced
chi2 of 1; the 68% region (dchi2 < 2.3) gives the offset error, and dchi2 at (0, 0) says
whether the source can be the target. Gaia offsets are from the TPF WCS, relative to the
KIC position.
"""
import sys
from pathlib import Path

import matplotlib
import numpy as np
import requests
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage, stats

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from pixel_share import tpf_for  # noqa: E402

GAIA = "https://gea.esac.esa.int/tap-server/tap/sync"


def gaia(ra, dec, r_arcsec=20, tries=4):
    q = (f"SELECT ra, dec, phot_g_mean_mag FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT(ra,dec), "
         f"CIRCLE({ra},{dec},{r_arcsec / 3600}))")
    for _ in range(tries):
        try:
            r = requests.post(GAIA, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=60)
            lines = r.text.strip().splitlines()
            if r.status_code == 200 and lines and lines[0].startswith("ra"):
                rows = [x.split(",") for x in lines[1:]]
                return np.array([[float(a) for a in x] for x in rows if len(x) == 3 and x[2]]).reshape(-1, 3)
        except Exception:                                        # noqa: BLE001
            pass
    raise RuntimeError("Gaia archive did not answer")


def lost_image(kic, tc, dur_h, window, inject=0.0, inject_shift=None):
    p = tpf_for(kic, tc)
    with fits.open(p) as h:
        d = h[1].data
        ap = (h[2].data & 2) > 0
        wcs = WCS(h[2].header)
        ra, dec = h[0].header["RA_OBJ"], h[0].header["DEC_OBJ"]
        t, f = d["TIME"], d["FLUX"].astype(float)
    if inject and inject_shift is None:                          # an on-target box dip: every pixel dims alike
        f = f.copy()
        f[np.abs(t - tc) < dur_h / 48] *= 1 - inject
    elif inject:                                                 # a dip of a source at (dx, dy) pix from the target:
        f = f.copy()                                             # the star image shifted there loses the same flux
        quiet = np.isfinite(t) & (np.abs(t - tc) > 2)
        with np.errstate(all="ignore"):
            star = np.nanmedian(f[quiet], axis=0)
        moved = ndimage.shift(np.nan_to_num(star), (inject_shift[1], inject_shift[0]), order=3, mode="constant")
        moved *= np.nansum(star) / np.sum(moved)
        f[np.abs(t - tc) < dur_h / 48] -= inject * moved
    dur = dur_h / 24
    good = np.isfinite(t) & np.all(np.isfinite(f[:, ap]), axis=1)
    near = good & (np.abs(t - tc) < dur / 2 + window)
    t, f = t[near], f[near]
    inn, oot = np.abs(t - tc) < dur / 4, np.abs(t - tc) > dur / 2 + 0.1
    A = np.vstack([np.ones_like(t), t - tc, (t - tc) ** 2]).T
    ny, nx = f.shape[1:]
    lost, err, img = np.full((ny, nx), np.nan), np.full((ny, nx), np.nan), np.full((ny, nx), np.nan)
    for i in range(ny):
        for j in range(nx):
            y = f[:, i, j]
            if not np.all(np.isfinite(y)):
                continue
            c = np.linalg.lstsq(A[oot], y[oot], rcond=None)[0]
            m = A @ c
            lost[i, j] = np.mean(m[inn] - y[inn])
            err[i, j] = np.std(y[oot] - m[oot]) / np.sqrt(inn.sum())
            img[i, j] = np.mean(m[inn])
    return dict(lost=lost, err=err, img=img, ap=ap, wcs=wcs, ra=ra, dec=dec)


def analyse(kic, tc, dur_h, inject=0.0):
    best = None
    for w in (0.6, 1.0):
        r = lost_image(kic, tc, dur_h, w, inject)
        use = ndimage.binary_dilation(r["ap"]) & np.isfinite(r["lost"])
        e = np.sqrt(np.nansum(r["err"][use] ** 2))
        if best is None or e < best[1]:
            best = (r, e)
    r = best[0]
    use = ndimage.binary_dilation(r["ap"]) & np.isfinite(r["lost"])
    L, E, I = r["lost"][use], r["err"][use], r["img"][use]
    alpha = np.sum(L * I / E**2) / np.sum(I * I / E**2)
    chi2 = np.sum(((L - alpha * I) / E) ** 2)
    dof = use.sum() - 1
    yy, xx = np.indices(r["img"].shape)

    def cen(w):
        w = np.where(r["ap"], w, 0)
        return np.array([np.sum(w * xx), np.sum(w * yy)]) / np.sum(w)
    shift = cen(np.clip(r["lost"], 0, None)) - cen(r["img"])
    # where is the source? the star image shifted by (dx, dy) pixels, scaled, fitted to the lost light
    img0 = np.nan_to_num(r["img"])
    grid = np.arange(-1.5, 1.501, 0.05)
    chi = np.full((len(grid), len(grid)), np.inf)
    for a_, dy in enumerate(grid):
        for b_, dx in enumerate(grid):
            M = ndimage.shift(img0, (dy, dx), order=3, mode="nearest")[use]
            k = np.sum(L * M / E**2) / np.sum(M * M / E**2)
            chi[a_, b_] = np.sum(((L - k * M) / E) ** 2)
    a_, b_ = np.unravel_index(np.argmin(chi), chi.shape)
    scale = max(1.0, chi.min() / (dof - 2))                      # inflate errors to a reduced chi2 of 1
    dchi = (chi - chi.min()) / scale
    ok = dchi < 2.30                                            # 68% region for two parameters
    gy, gx = np.meshgrid(grid, grid, indexing="ij")
    at0 = float(dchi[np.argmin(np.abs(grid)), np.argmin(np.abs(grid))])
    r.update(alpha=alpha, chi2=chi2, dof=dof, p=float(stats.chi2.sf(chi2, dof)), shift=shift,
             z=(r["lost"] - alpha * r["img"]) / r["err"], best=(grid[b_], grid[a_]),
             err_xy=(np.ptp(gx[ok]) / 2, np.ptp(gy[ok]) / 2), dchi_target=at0, chi_scale=scale,
             p_target=float(stats.chi2.sf(at0, 2)))
    return r


def calibrate(kic, tc, dur_h, depth, n=15, seed=0):
    """The same fit for on-target box dips of this depth injected at random times of the same
    quarter (away from the real dip): the spread of the fitted offsets and of dchi2 at the star."""
    from astropy.io import fits as _f
    t = _f.getdata(tpf_for(kic, tc), 1)["TIME"]
    t = t[np.isfinite(t)]
    rng = np.random.default_rng(seed)
    res = []
    while len(res) < n:
        c = rng.uniform(t.min() + 1.2, t.max() - 1.2)
        if abs(c - tc) < 2 or np.sum(np.abs(t - c) < dur_h / 48) < 0.8 * dur_h * 2:
            continue
        try:
            r = analyse(kic, c, dur_h, depth)
        except Exception:                                        # noqa: BLE001
            continue
        res.append((r["best"][0], r["best"][1], r["dchi_target"], np.sqrt(r["chi_scale"])))
    return np.array(res)


def main():
    if sys.argv[1] == "--calibrate":
        a = sys.argv[2:]
        for k in range(0, len(a), 4):
            kic, tc, dh, dep = int(a[k]), float(a[k + 1]), float(a[k + 2]), float(a[k + 3]) * 1e-6
            c = calibrate(kic, tc, dh, dep)
            off = np.hypot(c[:, 0], c[:, 1])
            print(f"KIC {kic}: {len(c)} injected on-target dips of {dep*1e6:.0f} ppm, {dh} h: offset median {np.median(off):.2f}, "
                  f"90% {np.percentile(off, 90):.2f}, max {off.max():.2f} pix; dchi2 at the star median {np.median(c[:, 2]):.1f}, "
                  f"90% {np.percentile(c[:, 2], 90):.1f}; error inflation median {np.median(c[:, 3]):.1f}", flush=True)
        return
    out, a = sys.argv[1], sys.argv[2:]
    cases = [(int(a[k]), float(a[k + 1]), float(a[k + 2])) for k in range(0, len(a), 3)]
    fig, axes = plt.subplots(len(cases), 3, figsize=(11, 3.4 * len(cases)), squeeze=False)
    for (kic, tc, dh), ax in zip(cases, axes):
        r = analyse(kic, tc, dh)
        src = gaia(r["ra"], r["dec"])
        x0, y0 = r["wcs"].all_world2pix([r["ra"]], [r["dec"]], 0)
        ys, xs = np.unravel_index(np.nanargmax(r["img"]), r["img"].shape)
        print(f"KIC {kic} at {tc}: depth {r['alpha'] * 1e6:.0f} ppm; chi2 on the target {r['chi2']:.1f} / {r['dof']}; "
              f"source offset from the star ({r['best'][0]:+.2f} +- {r['err_xy'][0]:.2f}, {r['best'][1]:+.2f} +- "
              f"{r['err_xy'][1]:.2f}) pix, dchi2 at the star {r['dchi_target']:.1f} (p {r['p_target']:.2g}, errors x"
              f"{np.sqrt(r['chi_scale']):.1f})", flush=True)
        for ra_, de_, g in src:
            x, y = r["wcs"].all_world2pix([ra_], [de_], 0)
            sep = 3600 * np.hypot((ra_ - r["ra"]) * np.cos(np.radians(r["dec"])), de_ - r["dec"])
            print(f"    Gaia G {g:5.2f} at {sep:4.1f}\": offset from the target ({x[0] - x0[0]:+.2f}, {y[0] - y0[0]:+.2f}) pix")
        ax[0].imshow(r["img"], origin="lower", cmap="viridis")
        ax[1].imshow(r["lost"], origin="lower", cmap="viridis")
        zmax = max(4, np.nanmax(np.abs(r["z"])))
        im = ax[2].imshow(r["z"], origin="lower", cmap="RdBu_r", vmin=-zmax, vmax=zmax)
        plt.colorbar(im, ax=ax[2], fraction=0.046)
        for k, axx in enumerate(ax):
            axx.contour(r["ap"], levels=[0.5], colors="w" if k < 2 else "k", linewidths=0.8)
            if len(src):
                x, y = r["wcs"].all_world2pix(src[:, 0], src[:, 1], 0)
                g = src[:, 2]
                axx.scatter(x, y, s=np.clip(60 - 3 * (g - 10) ** 1.3, 4, 60), facecolors="none",
                            edgecolors="r", linewidths=0.8)
            axx.set_xlim(-0.5, r["img"].shape[1] - 0.5); axx.set_ylim(-0.5, r["img"].shape[0] - 0.5)
        ax[0].set_title(f"KIC {kic} {tc}: star image + Gaia", fontsize=8)
        ax[1].set_title(f"lost flux; best source offset ({r['best'][0]:+.2f}, {r['best'][1]:+.2f}) pix", fontsize=8)
        x0, y0 = r["wcs"].all_world2pix([r["ra"]], [r["dec"]], 0)
        ax[1].plot(x0[0] + r["best"][0], y0[0] + r["best"][1], "w+", ms=12, mew=2)
        ax[2].set_title(f"(lost - depth x star) / sigma; chi2 {r['chi2']:.0f}/{r['dof']}, p {r['p']:.2g}", fontsize=8)
    fig.tight_layout(); fig.savefig(out, dpi=80)


if __name__ == "__main__":
    main()
