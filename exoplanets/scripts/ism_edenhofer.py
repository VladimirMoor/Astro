"""Трёхмерная карта пыли Edenhofer et al. 2024 (A&A 685, A82; Zenodo 8187943) для звёзд наших полей.

Файл mean_and_std_healpix.fits (3,25 ГБ): HDU MEAN — плотность пыли (E Zhang, Green & Rix 2023 на пк)
в 516 сферических слоях × 786432 пикселя HEALPix (NSIDE 256, NEST); слой — строка float32 (big-endian).
Скачиваем не весь файл, а только куски строк, покрывающие наши поля (HTTP Range), и кэшируем.

Запуск: <python с numpy/astropy> scripts/ism_edenhofer.py plan | fetch | apply
"""
import concurrent.futures as cf
import json
import math
import pathlib
import subprocess
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
CACHE = ROOT / "data" / "ism_trends"
EH = ROOT / "data" / "edenhofer"
URL = "https://zenodo.org/records/8187943/files/mean_and_std_healpix.fits?download=1"
NSIDE, NPIX, NR = 256, 786432, 516
MEAN0 = 5760                      # начало данных HDU MEAN
STD0 = 1623202560 + 2880          # начало данных HDU STD (заголовок — один блок 2880)
RAD0 = 3246405120 + 5760         # таблица границ слоёв (517 × float32); заголовок — два блока
FIELDS = ["ophiuchus", "taurus", "cra", "lupus", "chamaeleon", "perseus", "orionA", "ctrl_hilat"]
GAP = 4096                        # пиксели с разрывом меньше — в один кусок


def _spread(v):
    v = v.astype(np.int64) & 0xFFFF
    v = (v | (v << 8)) & 0x00FF00FF
    v = (v | (v << 4)) & 0x0F0F0F0F
    v = (v | (v << 2)) & 0x33333333
    v = (v | (v << 1)) & 0x55555555
    return v


def ang2pix_nest(nside, theta, phi):
    """HEALPix ang2pix в схеме NEST (Górski et al. 2005), theta — коширота, phi — долгота, радианы."""
    z = np.cos(theta)
    za = np.abs(z)
    tt = np.mod(phi, 2 * np.pi) * (2 / np.pi)  # 0..4
    face = np.zeros(len(z), np.int64)
    ix = np.zeros(len(z), np.int64)
    iy = np.zeros(len(z), np.int64)
    eq = za <= 2 / 3
    # экваториальная зона
    temp1 = nside * (0.5 + tt[eq])
    temp2 = nside * (z[eq] * 0.75)
    jp = (temp1 - temp2).astype(np.int64)
    jm = (temp1 + temp2).astype(np.int64)
    ifp, ifm = jp // nside, jm // nside
    f = np.where(ifp == ifm, ifp | 4, np.where(ifp < ifm, ifp, ifm + 8))
    face[eq], ix[eq], iy[eq] = f, jm & (nside - 1), nside - (jp & (nside - 1)) - 1
    # полярные шапки
    pc = ~eq
    ntt = np.minimum(tt[pc].astype(np.int64), 3)
    tp = tt[pc] - ntt
    tmp = nside * np.sqrt(3 * (1 - za[pc]))
    jp = np.minimum((tp * tmp).astype(np.int64), nside - 1)
    jm = np.minimum(((1 - tp) * tmp).astype(np.int64), nside - 1)
    north = z[pc] >= 0
    face[pc] = np.where(north, ntt, ntt + 8)
    ix[pc] = np.where(north, nside - jm - 1, jp)
    iy[pc] = np.where(north, nside - jp - 1, jm)
    return face * nside * nside + _spread(ix) + (_spread(iy) << 1)


def star_pixels(name):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    s = dict(np.load(CACHE / f"{name}_src.npz", allow_pickle=True))
    c = SkyCoord(ra=s["ra"] * u.deg, dec=s["dec"] * u.deg).galactic
    pix = ang2pix_nest(NSIDE, np.radians(90 - c.b.deg), np.radians(c.l.deg))
    return s["source_id"], pix, c.l.deg, c.b.deg


def chunks(pix):
    u = np.unique(pix)
    cut = np.flatnonzero(np.diff(u) > GAP) + 1
    return [(int(g[0]), int(g[-1])) for g in np.split(u, cut)]


def plan():
    tot = 0
    out = {}
    for n in FIELDS:
        _, pix, l, b = star_pixels(n)
        ch = chunks(pix)
        nbytes = sum((b1 - a + 1) * 4 for a, b1 in ch) * NR
        tot += nbytes
        out[n] = ch
        print(f"{n:11s} l {np.median(l):6.1f} b {np.median(b):6.1f}  пикселей {len(np.unique(pix)):6d}  кусков {len(ch):3d}  "
              f"запросов {len(ch) * NR:6d}  {nbytes / 1e6:6.1f} МБ")
    print(f"всего {tot / 1e6:.0f} МБ")
    EH.mkdir(parents=True, exist_ok=True)
    json.dump(out, open(EH / "plan.json", "w"))


def get_range(a, b):
    r = subprocess.run(["curl", "-sfL", "--retry", "5", "--retry-delay", "3", "--max-time", "120", "-r", f"{a}-{b}", URL],
                       capture_output=True, check=True)
    if len(r.stdout) != b - a + 1:
        raise IOError(f"range {a}-{b}: got {len(r.stdout)}")
    return r.stdout


def get_multi(ranges, tries=8):
    """Несколько диапазонов одним запросом (ответ multipart/byteranges). Возвращает список bytes в том же порядке."""
    import re
    import time
    spec = ",".join(f"{a}-{b}" for a, b in ranges)
    for t in range(tries):
        r = subprocess.run(["curl", "-sL", "--max-time", "300", "-w", "\n%{http_code}", "-r", spec, URL], capture_output=True)
        body, _, code = r.stdout.rpartition(b"\n")
        if code == b"206":
            break
        time.sleep(20 * (t + 1))
    else:
        raise IOError(f"HTTP {code!r}")
    if len(ranges) == 1:
        return [body]
    out = {}
    for m in re.finditer(rb"Content-Range: bytes (\d+)-(\d+)/\d+\r?\n\r?\n", body):
        a, b = int(m.group(1)), int(m.group(2))
        out[a] = body[m.end():m.end() + b - a + 1]
    res = [out.get(a) for a, b in ranges]
    if any(x is None or len(x) != b - a + 1 for x, (a, b) in zip(res, ranges)):
        raise IOError("multipart parse failed")
    return res


def fetch(batch=64):
    import time
    EH.mkdir(parents=True, exist_ok=True)
    rad = EH / "radii.npy"
    if not rad.exists():
        np.save(rad, np.frombuffer(get_multi([(RAD0, RAD0 + 517 * 4 - 1)])[0], ">f4").astype(float))
    pl = json.load(open(EH / "plan.json"))
    for n, ch in pl.items():
        for a, b in ch:
            f = EH / f"mean_{a}_{b}.npy"
            if f.exists():
                continue
            w = b - a + 1
            arr = np.zeros((NR, w), np.float32)
            for r0 in range(0, NR, batch):
                rows = range(r0, min(NR, r0 + batch))
                rg = [(MEAN0 + (r * NPIX + a) * 4, MEAN0 + (r * NPIX + a) * 4 + w * 4 - 1) for r in rows]
                for r, v in zip(rows, get_multi(rg)):
                    arr[r] = np.frombuffer(v, ">f4")
                time.sleep(0.5)
            np.save(f, arr)
            print(n, a, b, "ok", flush=True)


# расстояние облака, пк (как в REPORT.md); пыль ближе D_CUT = d + 150 пк считаем «облаком и передним планом»
D_CLOUD = {"ophiuchus": 139, "taurus": 140, "cra": 152, "lupus": 155, "chamaeleon": 190, "perseus": 300, "orionA": 400,
           "ctrl_hilat": 150}


def apply():
    """Для каждой звезды: столб пыли по карте до D_CUT (облако), от D_CUT до звезды (фон, до 1250 пк) и всего.
    Пишет data/ism_trends/<name>_eh.npz."""
    rb = np.load(EH / "radii.npy")
    dr = np.diff(rb)
    pl = json.load(open(EH / "plan.json"))
    for n in FIELDS:
        sid, pix, _, _ = star_pixels(n)
        src = dict(np.load(CACHE / f"{n}_src.npz", allow_pickle=True))
        d = 1000 / np.maximum(src["parallax"], 1e-3)
        cols = np.full((len(sid), NR), np.nan, np.float32)
        for a, b in pl[n]:
            arr = np.load(EH / f"mean_{a}_{b}.npy")
            m = (pix >= a) & (pix <= b)
            cols[m] = arr[:, pix[m] - a].T
        cum = np.concatenate([np.zeros((len(sid), 1)), np.cumsum(cols * dr, axis=1)], axis=1)  # E до каждой границы

        def at(x):
            x = np.clip(x, rb[0], rb[-1])
            k = np.clip(np.searchsorted(rb, x) - 1, 0, NR - 1)
            fr = (x - rb[k]) / dr[k]
            i = np.arange(len(x))
            return cum[i, k] + fr * (cum[i, k + 1] - cum[i, k])
        dcut = D_CLOUD[n] + 150.0
        e_cloud = at(np.minimum(np.full(len(d), dcut), d))
        e_tot = at(d)
        np.savez(CACHE / f"{n}_eh.npz", source_id=sid, e_cloud=e_cloud, e_beyond=e_tot - e_cloud, e_total=e_tot,
                 e_1250=at(np.full(len(d), 1250.0)), r_max=float(rb[-1]), r_min=float(rb[0]))
        g = np.isfinite(src["ebpminrp"]) & (d > 400) & (src["parallax_over_error"] > 5)
        c = np.corrcoef(e_tot[g], src["ebpminrp"][g])[0, 1]
        k = np.median(src["ebpminrp"][g & (e_tot > 0.1)] / e_tot[g & (e_tot > 0.1)]) if (g & (e_tot > 0.1)).any() else np.nan
        print(f"{n:11s} звёзд {len(sid):6d}  E_облако медиана {np.median(e_cloud[g]):.3f}  E_фон {np.median((e_tot - e_cloud)[g]):.3f}  "
              f"корр. с E(BP−RP) Gaia {c:.2f}  E(BP−RP)/E_карта {k:.2f}  слои {rb[0]:.0f}–{rb[-1]:.0f} пк", flush=True)


K_EBPRP = 1.45  # E(BP−RP) Gaia / E карты: медиана по облакам (1,34–1,85)


def use_map_extinction(kind="e_cloud"):
    """Подменить E(BP−RP) GSP-Phot на пыль по карте (облако: до d_облака+150 пк), ×K_EBPRP.
    Исходное значение остаётся в s["e_gaia"]."""
    import ism_chroma
    import ism_colour_trends as ict
    orig = ict.load_joined

    def lj(name):
        s, tr = orig(name)
        z = np.load(CACHE / f"{name}_eh.npz")
        o = np.argsort(z["source_id"])
        j = np.clip(np.searchsorted(z["source_id"][o], s["source_id"]), 0, len(o) - 1)
        ok = z["source_id"][o][j] == s["source_id"]
        s["e_gaia"] = s["ebpminrp"]
        s["ebpminrp"] = np.where(ok, K_EBPRP * z[kind][o][j], np.nan)
        s["e_map_total"] = np.where(ok, K_EBPRP * z["e_total"][o][j], np.nan)
        return s, tr
    ict.load_joined = lj
    ism_chroma.load_joined = lj
    return lj


if __name__ == "__main__":
    {"plan": plan, "fetch": fetch, "apply": apply}[sys.argv[1]]()
