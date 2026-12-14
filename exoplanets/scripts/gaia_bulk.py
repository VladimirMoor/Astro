"""Доступ к массовому хранилищу Gaia DR4 (CDN, VOParquet) без архива: регион неба -> файлы.

Файлы разложены по «регионам»: символ базового пикселя HEALPix (0-9, A, B) и дальше цифры 0-3
вложенного (nested) деления. Номер HEALPix уровня 12 у источника = source_id // 2**35.
Чтение parquet требует pyarrow (берётся интерпретатор с pyarrow, см. README отчёта).
"""
import math
import pathlib
import re
import time
import urllib.request

CDN = "https://gaia-dr4.eu-1.cdn77-storage.com/"


def _xy2pix(ix, iy, order):
    p = 0
    for b in range(order):
        p |= ((ix >> b) & 1) << (2 * b) | ((iy >> b) & 1) << (2 * b + 1)
    return p


def ang2pix_nest(order, ra_deg, dec_deg):
    nside = 1 << order
    z = math.sin(math.radians(dec_deg))
    tt = (math.radians(ra_deg) % (2 * math.pi)) * 2 / math.pi
    za = abs(z)
    if za <= 2 / 3:
        t1, t2 = nside * (0.5 + tt), nside * z * 0.75
        jp, jm = int(t1 - t2), int(t1 + t2)
        ifp, ifm = jp // nside, jm // nside
        face = (ifp | 4) if ifp == ifm else (ifp if ifp < ifm else ifm + 8)
        ix, iy = jm & (nside - 1), nside - (jp & (nside - 1)) - 1
    else:
        ntt = min(3, int(tt))
        tp = tt - ntt
        tmp = nside * math.sqrt(3 * (1 - za))
        jp, jm = min(int(tp * tmp), nside - 1), min(int((1 - tp) * tmp), nside - 1)
        if z >= 0:
            face, ix, iy = ntt, nside - jm - 1, nside - jp - 1
        else:
            face, ix, iy = ntt + 8, jp, jm
    return face * nside * nside + _xy2pix(ix, iy, order)


def region_digits(pix12):
    """Полная строка региона уровня 12: базовый пиксель одним символом (0-9, A, B) + 12 цифр 0-3."""
    face, sub = divmod(pix12, 4 ** 12)
    d = "".join(str((sub >> (2 * (11 - k))) & 3) for k in range(12))
    return "0123456789AB"[face] + d


def file_index(product):
    """Список (путь, размер) файлов продукта, например 'Photometry/EpochPhotometry'."""
    url = f"{CDN}Gaia/gdr4/{product}/_data_file_sizes.txt"
    cache = pathlib.Path(__file__).resolve().parents[1] / "data" / "gaia_bulk" / (product.replace("/", "_") + "_sizes.txt")
    if cache.exists():
        text = cache.read_text()
    else:
        for attempt in range(6):  # CDN иногда рвёт TLS-соединение
            try:
                text = urllib.request.urlopen(url, timeout=120).read().decode()
                break
            except OSError:
                if attempt == 5:
                    raise
                time.sleep(10 * (attempt + 1))
        cache.parent.mkdir(parents=True, exist_ok=True)
        cache.write_text(text)
    out = []
    for line in text.splitlines():
        p, s = line.split("\t")
        out.append((p.lstrip("./"), int(s)))
    return out


def files_for(product, ra, dec, index=None):
    """Файлы региона, содержащего точку (ra, dec)."""
    full = region_digits(ang2pix_nest(12, ra, dec))
    index = index or file_index(product)
    regs = {m.group(1) for p, _ in index if (m := re.search(r"region=([0-9AB]+)/", p))}
    reg = [r for r in regs if full.startswith(r)]
    assert len(reg) == 1, reg
    return reg[0], [(f"Gaia/gdr4/{product}/{p}", s) for p, s in index if f"region={reg[0]}/" in p]
