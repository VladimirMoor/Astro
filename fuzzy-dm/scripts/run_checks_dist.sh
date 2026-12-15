#!/bin/zsh
# Проверка: жёсткое априорное расстояние (2%).
cd "${0:A:h}/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
PY=${PY:-python3}  # python with numpy/scipy/emcee
for g in Fornax Sculptor UrsaMinor Draco; do
  DIST_SIG=0.02 FIT_TAG=_d2 taskpolicy -c utility nice -n 15 $PY scripts/fit_fdm.py baseline $g
  DIST_SIG=0.02 FIT_TAG=_d2 taskpolicy -c utility nice -n 15 $PY scripts/fit_fdm.py profile $g
done
echo DIST_DONE
