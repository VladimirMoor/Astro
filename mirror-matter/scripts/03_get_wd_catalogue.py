"""Gentile Fusillo et al. (2021) Gaia EDR3 white-dwarf catalogue, restricted to 100 pc (VizieR J/MNRAS/508/3877)."""
import pyvo
tap = pyvo.dal.TAPService("https://tapvizier.cds.unistra.fr/TAPVizieR/tap")
t = tap.search('SELECT * FROM "J/MNRAS/508/3877/maincat" WHERE Plx > 10', maxrec=200000).to_table()
t.write("data/gf21_wd_100pc.fits", overwrite=True)
print(len(t), "rows;", t.colnames)
