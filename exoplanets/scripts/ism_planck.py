"""Направление магнитного поля по поляризации пыли Planck (шестнадцатая часть REPORT.md).
Карта: Planck PR3 GNILC, тепловая пыль 353 ГГц, IQU, переменное разрешение (5′ в ярких областях),
COM_CompMap_IQU-thermaldust-gnilc-varres_2048_R3.00.fits (IRSA, 2 ГБ, HEALPix nside 2048, NESTED, галактические).
Целиком карта не нужна: в порядке NESTED пиксели nside 64 — непрерывные блоки по 1024 строки (40 байт строка),
поэтому скачиваются только блоки, где лежат наши звёзды (HTTP Range), кэш data/planck/blocks/<p64>.npy.
Для каждой звезды пары (за облаком и партнёр): I, Q, U, ковариации, FWHM; угол поляризации (IAU)
ψ = ½·atan2(−U, Q) (в файле соглашение COSMO); пылинки выстраиваются поперёк поля, поэтому поле на небе
направлено под углом ψ + 90°. Угол пересчитывается из галактических координат в экваториальные (позиционный угол от севера к востоку).
Запуск: <python> scripts/ism_planck.py [облака]. Выход: data/ism_trends/<name>_planck.npz."""
import pathlib
import sys
import time
import urllib.request

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402

URL = ("https://irsa.ipac.caltech.edu/data/Planck/release_3/all-sky-maps/maps/component-maps/foregrounds/"
       "COM_CompMap_IQU-thermaldust-gnilc-varres_2048_R3.00.fits")
NSIDE, NS_BLK = 2048, 64
ROW = 40
BLK = (NSIDE // NS_BLK) ** 2
DIR = ROOT / "data" / "planck" / "blocks"


def spread(v):
    v = v.astype(np.int64)
    out = np.zeros_like(v)
    for i in range(16):
        out |= ((v >> i) & 1) << (2 * i)
    return out


def ang2pix_nest(nside, theta, phi):
    z = np.cos(theta)
    za = np.abs(z)
    tt = np.mod(phi, 2 * np.pi) / (np.pi / 2)
    face, ix, iy = (np.zeros(len(z), np.int64) for _ in range(3))
    eq = za <= 2 / 3
    t1 = nside * (0.5 + tt[eq])
    t2 = nside * z[eq] * 0.75
    jp = (t1 - t2).astype(np.int64)
    jm = (t1 + t2).astype(np.int64)
    ifp, ifm = jp // nside, jm // nside
    face[eq] = np.where(ifp == ifm, ifp | 4, np.where(ifp < ifm, ifp, ifm + 8))
    ix[eq] = jm & (nside - 1)
    iy[eq] = nside - (jp & (nside - 1)) - 1
    po = ~eq
    ntt = np.minimum(tt[po].astype(np.int64), 3)
    tp = tt[po] - ntt
    tmp = nside * np.sqrt(3 * (1 - za[po]))
    jp = np.minimum((tp * tmp).astype(np.int64), nside - 1)
    jm = np.minimum(((1 - tp) * tmp).astype(np.int64), nside - 1)
    north = z[po] >= 0
    face[po] = np.where(north, ntt, ntt + 8)
    ix[po] = np.where(north, nside - jm - 1, jp)
    iy[po] = np.where(north, nside - jp - 1, jm)
    return face * nside * nside + spread(ix) + (spread(iy) << 1)


def data_offset():
    f = ROOT / "data" / "planck" / "offset.txt"
    if f.exists():
        return int(f.read_text())
    req = urllib.request.Request(URL, headers={"Range": "bytes=0-28799"})
    h = urllib.request.urlopen(req, timeout=60).read()
    ends = [i for i in range(0, len(h), 80) if h[i:i + 8] == b"END     "]
    off = (ends[1] // 2880 + 1) * 2880
    f.write_text(str(off))
    return off


def block(p64, off):
    f = DIR / f"{p64}.npy"
    if f.exists():
        return np.load(f)
    a = off + p64 * BLK * ROW
    req = urllib.request.Request(URL, headers={"Range": f"bytes={a}-{a + BLK * ROW - 1}"})
    for attempt in range(8):
        try:
            raw = urllib.request.urlopen(req, timeout=60).read()
            if len(raw) == BLK * ROW:
                break
        except OSError:
            pass
        time.sleep(5 * (attempt + 1))
    else:
        raise RuntimeError(f"блок {p64} не скачался")
    arr = np.frombuffer(raw, dtype=">f4").reshape(BLK, 10).astype(np.float32)
    np.save(f, arr)
    return arr


def gal_pa(ra, dec):
    """Позиционный угол (от севера к востоку, экваториальный) направления на галактический север в точке."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    c = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame="icrs")
    g = c.galactic
    n = SkyCoord(l=g.l, b=g.b + 1 * u.arcmin, frame="galactic").icrs
    return c.position_angle(n).deg, g.l.rad, g.b.rad


def run(name):
    out = S.CACHE / f"{name}_planck.npz"
    if out.exists():
        return
    DIR.mkdir(parents=True, exist_ok=True)
    off = data_offset()
    s, V, a, b = S.pairs(name, *S.FIELDS[name], match=S.MATCH)
    ix = np.r_[a, b]
    pa_gn, l, bb = gal_pa(s["ra"][ix], s["dec"][ix])
    pix = ang2pix_nest(NSIDE, np.pi / 2 - bb, l)
    p64 = pix // BLK
    vals = np.full((len(ix), 10), np.nan, np.float32)
    for q in np.unique(p64):
        m = p64 == q
        vals[m] = block(int(q), off)[pix[m] - q * BLK]
    vals[vals < -1e29] = np.nan
    I, Q, U = vals[:, 0], vals[:, 1], vals[:, 2]
    psi_gal = 0.5 * np.degrees(np.arctan2(-U, Q))  # IAU, от галактического севера к востоку (рост l)
    b_pa = np.mod(psi_gal + 90.0 + pa_gn, 180.0)  # поле на небе, экваториальный позиционный угол
    P = np.hypot(Q, U)
    sP = np.sqrt(np.maximum((Q ** 2 * vals[:, 6] + U ** 2 * vals[:, 8] + 2 * Q * U * vals[:, 7]) / np.maximum(P ** 2, 1e-30), 0))
    np.savez(out, source_id=s["source_id"][ix], role=np.r_[np.ones(len(a), int), np.zeros(len(b), int)],
             I=I, Q=Q, U=U, P=P, snrP=P / np.maximum(sP, 1e-30), p=P / np.maximum(I, 1e-30), B_pa=b_pa, fwhm=vals[:, 9],
             n_blocks=len(np.unique(p64)))
    print(f"{name}: звёзд {len(ix)}, блоков {len(np.unique(p64))} ({len(np.unique(p64)) * BLK * ROW / 1e6:.0f} МБ); "
          f"I за облаком / партнёр: {np.nanmedian(I[:len(a)]):.2e} / {np.nanmedian(I[len(a):]):.2e}; "
          f"p медиана {np.nanmedian(P[:len(a)] / I[:len(a)]):.3f}; S/N(P) медиана {np.nanmedian((P / sP)[:len(a)]):.1f}", flush=True)


if __name__ == "__main__":
    # проверка: nside 1, экватор, φ = 0 -> пиксель 4; полюса -> грани 0..3 и 8..11
    assert ang2pix_nest(1, np.array([np.pi / 2]), np.array([0.0]))[0] == 4
    assert ang2pix_nest(1, np.array([0.1]), np.array([0.1]))[0] == 0
    assert ang2pix_nest(1, np.array([np.pi - 0.1]), np.array([0.1]))[0] == 8
    for n in (sys.argv[1:] or S.CLOUD):
        run(n)
