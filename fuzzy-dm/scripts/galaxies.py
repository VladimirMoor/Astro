"""Параметры карликов. Центры, D, R_h и эллиптичность — как в del Pino et al. 2026 (arXiv:2612.13680, табл. 1);
центры и позиционные углы — McConnachie 2012 / Muñoz et al. 2018. r_sel — радиус выборки из Gaia, градусы."""
GAL = {
    "Fornax":    dict(ra=39.9971, dec=-34.4492, D=143.0, Rh=610.0, ell=0.31, pa=41.0, r_sel=1.3),
    "Sculptor":  dict(ra=15.0392, dec=-33.7092, D=84.0, Rh=237.0, ell=0.29, pa=94.0, r_sel=1.3),
    "Draco":     dict(ra=260.0517, dec=57.9153, D=82.0, Rh=179.0, ell=0.31, pa=89.0, r_sel=0.9),
    "UrsaMinor": dict(ra=227.2854, dec=67.2225, D=70.0, Rh=269.0, ell=0.52, pa=50.0, r_sel=1.1),
}
# Глобальные дисперсии del Pino+2026 (табл. 2), км/с, для сверки нашей обработки
DELPINO = {
    "Fornax":    dict(los=11.86, R=14.9, T=11.6, R_uas=22.1, T_uas=17.2),
    "Sculptor":  dict(los=9.25, R=10.0, T=8.8, R_uas=25.1, T_uas=22.1),
    "Draco":     dict(los=9.10, R=6.8, T=6.2, R_uas=17.7, T_uas=16.0),
    "UrsaMinor": dict(los=8.28, R=8.7, T=7.1, R_uas=26.2, T_uas=21.4),
}
