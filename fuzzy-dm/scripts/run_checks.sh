#!/bin/zsh
# Контрольные прогоны: только лучевые скорости; строгая связь ядро-гало. Тихий режим (E-ядра), один процесс.
cd "${0:A:h}/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
PY=${PY:-python3}  # python with numpy/scipy/emcee
for g in Sculptor UrsaMinor Draco Fornax; do
  [ -f results/fits/${g}_baseline_los.json ] || taskpolicy -c utility nice -n 15 $PY scripts/fit_fdm.py baseline_los $g
  taskpolicy -c utility nice -n 15 $PY scripts/fit_fdm.py profile_los $g
done
for g in Sculptor UrsaMinor Draco Fornax; do
  taskpolicy -c utility nice -n 15 $PY scripts/fit_fdm.py profile_strict $g
done
echo CHECKS_DONE
# шире центральная анизотропия (beta0 до -3) для всех галактик
for g in UrsaMinor Draco Sculptor Fornax; do
  BETA0_MIN=-3 FIT_TAG=_b3 taskpolicy -c utility nice -n 15 $PY scripts/fit_fdm.py baseline $g
  BETA0_MIN=-3 FIT_TAG=_b3 taskpolicy -c utility nice -n 15 $PY scripts/fit_fdm.py profile $g
done
echo CHECKS2_DONE
# численный шум: другой посев глобального поиска и обратный порядок тёплого старта не нужен — только посев
for g in Sculptor UrsaMinor Draco Fornax; do
  SEED=7 FIT_TAG=_seed7 taskpolicy -c utility nice -n 15 $PY scripts/fit_fdm.py profile $g
done
echo CHECKS3_DONE
