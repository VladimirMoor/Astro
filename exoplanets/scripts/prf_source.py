"""Which star lost the light? Kepler PRF fits of the lost-light image at the target and at
its Gaia neighbours.

    .venv/bin/python scripts/prf_source.py <out.png> <kic> <tc_bkjd> <duration_h> [--inject N] [--radius 12]

1. The lost-light image of the dip (per pixel: quadratic baseline outside the dip, mean
   loss in its central half, error from the out-of-dip scatter; scripts/pixel_map.py).
2. The Kepler PRF of this channel and place on the detector (lightkurve KeplerPRF, the
   calibration files of Bryson et al. 2010) is fitted to the star image out of the dip:
   position, flux, background. This fixes where the target sits on the pixels.
3. Gaia DR3 sources within --radius arcsec, moved to the Kepler epoch with their proper
   motions, are placed at their offsets from the target (TPF WCS for the direction and
   scale, the fitted target position for the zero point).
4. The lost light is fitted as a * PRF(source) for every source in turn, and with the
   source position free (grid of 0.02 pix): chi2 of each hypothesis, best position.
   Errors are inflated so that the best fit has a reduced chi2 of 1.
5. --inject N: the same for N box dips of the same depth put at random times of the
   quarter on the target (every pixel scaled down) and, in turn, on each neighbour (the
   real star image moved by cubic spline to the neighbour's offset loses the same flux).
   The distributions of dchi2(neighbour - target) for a dip that is really on the target
   or on a neighbour, with model errors like those of the real dip, are compared with
   the real value.
"""
import argparse
import sys
from pathlib import Path

import matplotlib
import numpy as np
import requests
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage, optimize

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from pixel_map import lost_image  # noqa: E402
from pixel_share import tpf_for  # noqa: E402

GAIA = "https://gea.esac.esa.int/tap-server/tap/sync"
KEPLER_EPOCH = {q: 2009.4 + 0.25 * q for q in range(18)}     # rough mid-quarter epochs (Q0 = 2009.4)


def gaia_sources(ra, dec, radius):
    q = (f"SELECT ra, dec, pmra, pmdec, phot_g_mean_mag FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT(ra,dec), "
         f"CIRCLE({ra},{dec},{radius / 3600})) ORDER BY phot_g_mean_mag")
    for _ in range(4):
        try:
            r = requests.post(GAIA, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=60)
            lines = r.text.strip().splitlines()
            if lines and lines[0].startswith("ra"):
                return np.array([[float(x) if x else 0.0 for x in ln.split(",")] for ln in lines[1:]])
        except Exception:                                        # noqa: BLE001
            pass
    raise RuntimeError("Gaia archive did not answer")


class Scene:
    def __init__(self, kic, tc):
        import lightkurve as lk
        self.path = tpf_for(kic, tc)
        tpf = lk.read(str(self.path), quality_bitmask="none")
        self.prf = tpf.get_prf_model()
        self.col0, self.row0 = tpf.column, tpf.row
        with fits.open(self.path) as h:
            self.wcs = WCS(h[2].header)
            self.ra, self.dec = h[0].header["RA_OBJ"], h[0].header["DEC_OBJ"]
            self.quarter = h[0].header["QUARTER"]

    def model(self, col, row, flux=1.0):
        return self.prf.evaluate(self.col0 + col, self.row0 + row, flux)


def fit_star(scene, img, err):
    """PRF position (pixel coordinates of the image), flux and background of the star."""
    ok = np.isfinite(img)
    y0, x0 = np.unravel_index(np.nanargmax(img), img.shape)

    def res(p):
        m = scene.model(p[0], p[1], p[2]) + p[3]
        return ((img - m) / err)[ok]
    p0 = [x0 + 0.5, y0 + 0.5, np.nansum(img), np.nanmedian(img)]
    s = optimize.least_squares(res, p0, x_scale=[0.1, 0.1, p0[2] * 0.01, 10])
    return s.x


def hypotheses(scene, lost, err, use, positions):
    L, E = lost[use], err[use]
    out = []
    for (c, r) in positions:
        M = scene.model(c, r)[use]
        a = np.sum(L * M / E**2) / np.sum(M * M / E**2)
        out.append((a, float(np.sum(((L - a * M) / E) ** 2))))
    return out


def free_fit(scene, lost, err, use, centre, half=1.5, step=0.02):
    g = np.arange(-half, half + step / 2, step)
    chi = np.full((len(g), len(g)), np.inf)
    L, E = lost[use], err[use]
    for i, dr in enumerate(g):
        for j, dc in enumerate(g):
            M = scene.model(centre[0] + dc, centre[1] + dr)[use]
            a = np.sum(L * M / E**2) / np.sum(M * M / E**2)
            chi[i, j] = np.sum(((L - a * M) / E) ** 2) if a > 0 else np.inf
    i, j = np.unravel_index(np.argmin(chi), chi.shape)
    return g[j], g[i], chi, g


def analyse(kic, tc, dur_h, radius, inject=0.0, scene=None, sources=None, inject_shift=None):
    scene = scene or Scene(kic, tc)
    best = None
    for w in (0.6, 1.0):
        r = lost_image(kic, tc, dur_h, w, inject, inject_shift)
        use = ndimage.binary_dilation(r["ap"]) & np.isfinite(r["lost"]) & np.isfinite(r["img"])
        e = np.sqrt(np.nansum(r["err"][use] ** 2))
        if best is None or e < best[1]:
            best = (r, e, use)
    r, _, use = best
    star_err = np.sqrt(np.clip(r["img"], 1, None) * 30 + 100)  # rough per-pixel error of the mean image (shape only)
    col, row, flux, bkg = fit_star(scene, r["img"], star_err)
    if sources is None:
        src = gaia_sources(scene.ra, scene.dec, radius)
        dt = KEPLER_EPOCH[scene.quarter] - 2016.0
        ra = src[:, 0] + src[:, 2] * dt / 3.6e6 / np.cos(np.radians(src[:, 1]))
        dec = src[:, 1] + src[:, 3] * dt / 3.6e6
        x, y = scene.wcs.all_world2pix(ra, dec, 0)
        k = 0                                                    # the target: the brightest source (sorted by G)
        sources = [(src[i, 4], 3600 * np.hypot((ra[i] - ra[k]) * np.cos(np.radians(dec[k])), dec[i] - dec[k]),
                    x[i] - x[k], y[i] - y[k]) for i in range(len(src))]
    pos = [(col + dx, row + dy) for (_, _, dx, dy) in sources]
    hyp = hypotheses(scene, r["lost"], r["err"], use, pos)
    bc, br, chi, g = free_fit(scene, r["lost"], r["err"], use, (col, row))
    dof = use.sum() - 3
    scale = max(1.0, chi.min() / dof)
    return dict(scene=scene, r=r, use=use, star=(col, row, flux, bkg), sources=sources, hyp=hyp, best=(bc, br),
                chi=chi, grid=g, scale=scale, dof=dof)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out"); ap.add_argument("kic", type=int); ap.add_argument("tc", type=float); ap.add_argument("dur", type=float)
    ap.add_argument("--inject", type=int, default=0)
    ap.add_argument("--radius", type=float, default=12)
    a = ap.parse_args()
    res = analyse(a.kic, a.tc, a.dur, a.radius)
    s, chi0 = res["scale"], res["hyp"][0][1]
    depth = res["hyp"][0][0] / res["star"][2]
    print(f"KIC {a.kic} at {a.tc}: star at ({res['star'][0]:.2f}, {res['star'][1]:.2f}) pix; free source position "
          f"({res['best'][0]:+.2f}, {res['best'][1]:+.2f}) pix from the star; chi2 min {res['chi'].min():.1f} / {res['dof']} "
          f"(errors x{np.sqrt(s):.1f}); depth on the target {depth * 1e6:.0f} ppm")
    for (g, sep, dx, dy), (amp, c2) in zip(res["sources"], res["hyp"]):
        frac = depth / 10 ** (-0.4 * (g - res["sources"][0][0]))   # eclipse depth this star needs for the dip
        print(f"  source G {g:5.2f} at {sep:4.1f}\" ({dx:+.2f}, {dy:+.2f}) pix: dchi2 vs target {(c2 - chi0) / s:+7.1f}; "
              f"needed eclipse depth of this star {frac:.1%}")
    if a.inject:
        from astropy.io import fits as _f
        t = _f.getdata(res["scene"].path, 1)["TIME"]
        t = t[np.isfinite(t)]
        # the same dip put on the target and on each neighbour (the star image moved to its Gaia offset)
        for k, (g, sep, dx, dy) in enumerate(res["sources"]):
            shift = None if k == 0 else (dx, dy)
            rng = np.random.default_rng(5)
            inj = []
            while len(inj) < a.inject:
                c = rng.uniform(t.min() + 1.2, t.max() - 1.2)
                if abs(c - a.tc) < 2 or np.sum(np.abs(t - c) < a.dur / 48) < 0.8 * a.dur * 2:
                    continue
                try:
                    q = analyse(a.kic, c, a.dur, a.radius, depth, res["scene"], res["sources"], shift)
                except Exception:                                # noqa: BLE001
                    continue
                inj.append([np.hypot(*q["best"])] + [(h[1] - q["hyp"][0][1]) / q["scale"] for h in q["hyp"][1:]])
            inj = np.array(inj)
            real = [(h[1] - res["hyp"][0][1]) / s for h in res["hyp"][1:]]
            line = "; ".join(f"dchi2(G {res['sources'][j + 1][0]:.1f} - target) median {np.median(inj[:, j + 1]):.1f}, "
                             f"16-84% {np.percentile(inj[:, j + 1], 16):.1f}..{np.percentile(inj[:, j + 1], 84):.1f}, "
                             f"share below the real {real[j]:.1f}: {np.mean(inj[:, j + 1] <= real[j]):.0%}"
                             for j in range(len(real)))
            print(f"{a.inject} dips injected on {'the target' if k == 0 else f'G {g:.2f} at {sep:.1f}'}: "
                  f"free offset median {np.median(inj[:, 0]):.2f} pix, share <= the real {np.hypot(*res['best']):.2f}: "
                  f"{np.mean(inj[:, 0] <= np.hypot(*res['best'])):.0%}; {line}", flush=True)

    fig, ax = plt.subplots(1, 3, figsize=(13, 4))
    r, (col, row) = res["r"], res["star"][:2]
    ax[0].imshow(r["img"], origin="lower"); ax[0].set_title(f"KIC {a.kic}: star image, Gaia sources", fontsize=9)
    ax[1].imshow(r["lost"], origin="lower"); ax[1].set_title(f"lost light at {a.tc}", fontsize=9)
    g, chi = res["grid"], (res["chi"] - res["chi"].min()) / s
    ext = [col + g[0], col + g[-1], row + g[0], row + g[-1]]
    im = ax[2].imshow(np.clip(chi, 0, 50), origin="lower", extent=ext, cmap="viridis_r")
    ax[2].contour(chi, levels=[2.3, 6.2, 11.8], colors="w", extent=ext, linewidths=0.8)
    plt.colorbar(im, ax=ax[2], fraction=0.046); ax[2].set_title("dchi2 of the source position (68/95/99.7%)", fontsize=9)
    for axx in ax:
        for k, (gm, sep, dx, dy) in enumerate(res["sources"]):
            axx.plot(col + dx - (0.5 if axx is not ax[2] else 0), row + dy - (0.5 if axx is not ax[2] else 0),
                     "r*" if k == 0 else "ro", ms=9 if k == 0 else 6, mfc="none")
    ax[2].set_xlim(ext[0], ext[1]); ax[2].set_ylim(ext[2], ext[3])
    fig.tight_layout(); fig.savefig(a.out, dpi=85)


if __name__ == "__main__":
    main()
