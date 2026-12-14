"""Model-independent upper limit on the local space density of faint objects in a CMD region,
converted to a limit on the fraction f of local dark matter in mirror stars carrying such a nugget.

For a nugget of absolute magnitude M_G, Gaia (with our quality cuts) sees it out to
d_max = min(100 pc, 10**((G_lim - M_G + 5)/5)). With N_obs objects in the region, the Poisson
95% upper limit N_up gives n < N_up / V(d_max), and f < n * M_MS / rho_DM.
"""
import sys
import numpy as np
from scipy.stats import chi2

RHO_DM = 0.0101          # M_sun / pc^3  (0.38 GeV/cm^3)
G_LIM = 20.0             # effective limit of the quality cuts (checked against the data)

def n_up(n_obs, cl=0.95):
    return 0.5 * chi2.ppf(cl, 2 * (n_obs + 1))

def d_max(MG, g_lim=G_LIM):
    return np.minimum(100.0, 10 ** ((g_lim - MG + 5) / 5))

def f_limit(MG, n_obs, m_ms=1.0, g_lim=G_LIM):
    V = 4 / 3 * np.pi * d_max(MG, g_lim) ** 3
    return n_up(n_obs) / V * m_ms / RHO_DM

if __name__ == "__main__":
    n_obs = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    for MG in [14, 15, 16, 17, 18, 19, 20, 21, 22]:
        print(f"M_G={MG:5.1f}  d_max={d_max(MG):6.1f} pc  f_max(M=1 Msun)={f_limit(MG, n_obs):.2e}"
              f"  f_max(M=0.3)={f_limit(MG, n_obs, 0.3):.2e}")
