"""Shared background counting for the f limits: DR4 quality sources in a CMD box inside a distance horizon.
Faint part (M_G >= 14): individual sources from the 100 pc faint sample (script 01/02), any horizon.
Bright part (M_G < 14): 0.05-mag histogram from script 27 (all within 100 pc; models reaching M_G < 14.5
always have a 100 pc horizon at G_lim = 20, so no distance cut is lost). A bin counts if its centre lies in the box."""
import sys, numpy as np
from astropy.table import Table
from scipy.stats import chi2
sys.path.insert(0, "scripts")
sel = __import__("02_select")
RHO_DM, G_LIM, M_MS, DBR, DMG = 0.0101, 20.0, 1.0, 0.2, 0.5
_t = sel.load("dr4"); _q = sel.quality(_t, "dr4")
MGo, BRo = np.asarray(_t["MG"])[_q], np.asarray(_t["bp_rp"])[_q]; Do = 1000 / np.asarray(_t["parallax"])[_q]
_f = MGo >= 14.0; MGo, BRo, Do = MGo[_f], BRo[_f], Do[_f]
_h = Table.read("data/dr4_100pc_bright_hist.fits"); _B = _h.meta.get("BIN", 0.05)
HC, HM, HN = np.asarray(_h["bp_rp_lo"]) + _B / 2, np.asarray(_h["MG_lo"]) + _B / 2, np.asarray(_h["n"])
_b = HM < 14.0; HC, HM, HN = HC[_b], HM[_b], HN[_b]

def dmax(MG): return min(100.0, 10 ** ((G_LIM - MG + 5) / 5))

def n_obs(MG, BR):
    dm = dmax(MG)
    n = int(np.sum((np.abs(BRo - BR) < DBR) & (np.abs(MGo - MG) < DMG) & (Do < dm)))
    if MG - DMG < 14.0:
        n += int(HN[(np.abs(HC - BR) < DBR) & (np.abs(HM - MG) < DMG)].sum())
    return n

_eta = None

def _load_eta():
    """Selection-efficiency grid eta(G, BP-RP) measured on GCNS (script 31)."""
    global _eta
    if _eta is None:
        e = Table.read("data/completeness_dr4.fits")
        gl, bl = np.unique(np.asarray(e["G_lo"])), np.unique(np.asarray(e["BR_lo"]))
        grid = np.asarray(e["eta"]).reshape(len(gl), len(bl))
        _eta = (gl, bl, grid, e.meta.get("GBIN", 0.25))
    return _eta

def eta(G, BR):
    gl, bl, grid, gb = _load_eta()
    i = np.clip(np.searchsorted(gl, G, side="right") - 1, 0, len(gl) - 1)
    j = np.clip(np.searchsorted(bl, BR, side="right") - 1, 0, len(bl) - 1)
    return grid[i, j]

def volume(MG, BR, complete=False, n=400):
    """Survey volume [pc^3] out to the model's horizon; with complete=True (default in f_max since
    script 31), weighted by the
    selection efficiency at the apparent magnitude G = M_G + 5 log10(d/10)."""
    dm = dmax(MG)
    if not complete:
        return 4 / 3 * np.pi * dm**3
    d = (np.arange(n) + 0.5) / n * dm
    w = eta(MG + 5 * np.log10(d / 10), np.full_like(d, BR))
    return float(np.sum(4 * np.pi * d**2 * w) * dm / n)

def f_max(MG, BR, cl=0.95, complete=True, m_ms=M_MS):
    if not (np.isfinite(MG) and np.isfinite(BR)): return np.inf, 0
    n = n_obs(MG, BR)
    return 0.5 * chi2.ppf(cl, 2 * (n + 1)) / volume(MG, BR, complete) * m_ms / RHO_DM, n
