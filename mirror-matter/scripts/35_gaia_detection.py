"""Gaia detection completeness (Cantat-Gaudin et al. 2023, A&A 669, A55), sky-averaged.

The GCNS-based efficiency eta(G, BP-RP) (script 31) is measured on sources Gaia did detect; it does
not include Gaia's own detection completeness. Here we take the empirical DR3 selection function:
completeness = sigmoid(G; M10) with M10 the median G of sources with <= 10 astrometric transits in
each HEALPix order-7 pixel (map allsky_M10_hpx7.hdf5, Zenodo record 21444145; formula and best-fit
parameters copied from the open-source gaiaunlimited package, surveyTCG.m10_to_completeness).
DR4 has about twice the transits of DR3, so the DR3 completeness is a lower bound for DR4 (conservative).
Nuggets within 100 pc are assumed isotropic, so we use the equal-area sky average c(G) and its
1st/5th percentile over pixels for the worst parts of the sky.

Output: data/gaia_detection_completeness.fits, figures/gaia_detection_completeness.png
"""
import h5py
import matplotlib
import numpy as np
from astropy.table import Table

matplotlib.use("Agg")
import matplotlib.pyplot as plt

P = dict(ax=0.9848761394197864, bx=0.6473155510230146, cx=0.6929084598209412,
         ay=-0.003935382139847386, by=0.2230529402297744, cy=-0.09331877468160235,
         az=0.006144107896473064, bz=0.03681705933744438, cz=0.35140564525722895,
         lim=20.519369625540833)


def m10_to_completeness(G, m10):
    m10 = np.asarray(m10, float)
    hi = m10 > P["lim"]

    def lin(a, b, c):
        y = a * m10 + b
        y[hi] = c * m10[hi] + (a - c) * P["lim"] + b
        return y

    G0 = lin(P["ax"], P["bx"], P["cx"])
    inv = lin(P["ay"], P["by"], P["cy"])
    sh = lin(P["az"], P["bz"], P["cz"])
    return 1 - (0.5 * (np.tanh((G - G0) / inv) + 1)) ** sh


def main():
    with h5py.File("data/selection_function/allsky_M10_hpx7.hdf5", "r") as f:
        m10 = f["data"][()][:, 2]
    m10 = m10[np.isfinite(m10)]
    G = np.arange(10.0, 22.01, 0.05)
    C = np.array([m10_to_completeness(np.full_like(m10, g), m10) for g in G])
    T = Table(dict(G=G, c_mean=C.mean(1), c_p01=np.percentile(C, 1, axis=1),
                   c_p05=np.percentile(C, 5, axis=1), c_p50=np.median(C, axis=1)))
    T.meta["SOURCE"] = "Cantat-Gaudin+2023 DR3 selection function, hpx7 M10 map, sky average"
    T.write("data/gaia_detection_completeness.fits", overwrite=True)
    for g in [17, 18, 19, 19.5, 20, 20.3, 20.5, 20.7, 21]:
        i = np.argmin(abs(G - g))
        print(f"G {g:5.1f}: mean {T['c_mean'][i]:.4f}  median {T['c_p50'][i]:.4f}  "
              f"5% {T['c_p05'][i]:.4f}  1% {T['c_p01'][i]:.4f}")
    plt.figure(figsize=(6, 4))
    for c, l in [("c_mean", "sky mean"), ("c_p05", "5th percentile"), ("c_p01", "1st percentile")]:
        plt.plot(G, T[c], label=l)
    plt.axvline(20, color="grey", ls=":")
    plt.xlabel("G")
    plt.ylabel("Gaia DR3 detection completeness")
    plt.xlim(16, 22)
    plt.legend()
    plt.title("Cantat-Gaudin+2023 selection function")
    plt.tight_layout()
    plt.savefig("figures/gaia_detection_completeness.png", dpi=120)


if __name__ == "__main__":
    main()
