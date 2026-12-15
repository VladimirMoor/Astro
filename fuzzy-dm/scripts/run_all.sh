#!/bin/zsh
# Полная цепочка для галактик из аргументов: экспорт звёзд, базовые модели, профиль по m22. Тихий режим (E-ядра).
cd "${0:A:h}/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
PY=${PY:-python3}  # python with numpy/scipy/emcee
for g in "$@"; do
  [ -f results/stars/$g.npz ] || taskpolicy -b nice -n 15 $PY scripts/export_stars.py $g
  [ -f results/fits/${g}_baseline.json ] || taskpolicy -b nice -n 15 $PY scripts/fit_fdm.py baseline $g
  taskpolicy -b nice -n 15 $PY scripts/fit_fdm.py profile $g
done
echo ALL_DONE "$@"
