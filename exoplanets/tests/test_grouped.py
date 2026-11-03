"""Synthetic checks of group timing: transits far too shallow to time one by one.

    .venv/bin/python tests/test_grouped.py
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from ttv.grouped import measure_grouped
from ttv.lightcurve import KEPLER_LONG_CADENCE
from ttv.model import TransitTemplate
from ttv.timing import measure_transit_times

PERIOD, T0, NOISE = 20.0, 5.0, 250e-6
# rp 0.014: ~200 ppm deep, ~6 h long -> S/N ~2.5 per transit, ~20 for all 70
TEMPLATE = TransitTemplate(PERIOD, rp=0.014, a=25.0, b=0.3)


def synthetic(ttv, rp=0.014, extra=None, seed=2):
    """Kepler-cadence data, quarter-like gaps; extra(time) adds anything else to the flux."""
    rng = np.random.default_rng(seed)
    time = np.arange(0.0, 1400.0, KEPLER_LONG_CADENCE)
    time = time[(time % 93.0) > 3.0]
    flux = np.ones_like(time)
    epochs = np.arange(0, int(time.max() / PERIOD) + 1)
    true_tc = T0 + PERIOD * epochs + ttv(epochs)
    if rp > 0:
        model = TransitTemplate(PERIOD, rp=rp, a=25.0, b=0.3)
        for tc in true_tc:
            flux *= model(time - tc)
    if extra is not None:
        flux += extra(time)
    flux += rng.normal(0, NOISE, time.size)
    return time, flux, epochs, true_tc


def _grouped(ttv, **kwargs):
    time, flux, epochs, true_tc = synthetic(ttv, **kwargs)
    groups, k, tried, _ = measure_grouped(time, flux, flux, TEMPLATE, PERIOD, T0, TEMPLATE.duration)
    return groups, k, epochs, true_tc


def test_single_transits_too_weak():
    """The premise: per-transit timing finds almost nothing at this depth."""
    time, flux, _, _ = synthetic(lambda n: 0 * n)
    res = measure_transit_times(time, flux, flux, TEMPLATE, PERIOD, T0, TEMPLATE.duration)
    assert (res.flag == "ok").sum() < 8


def test_flat_ephemeris_recovered():
    groups, k, epochs, true_tc = _grouped(lambda n: 0 * n)
    ok = groups[groups.flag == "ok"]
    assert k is not None and k <= 16, groups[["epoch", "flag", "dchi2", "dchi2_null"]]
    pull = ok.offset.values / ok.offset_err.values
    assert np.abs(pull).max() < 4.5, pull
    assert 0.5 < np.std(pull) < 1.6, "error bars badly calibrated"


def test_day_scale_step_recovered():
    """O-C jumps by +0.6 d (14 h) half-way: both levels must come out of the groups."""
    step = lambda n: np.where(n >= 35, 0.6, 0.0)
    groups, k, epochs, true_tc = _grouped(step)
    ok = groups[groups.flag == "ok"]
    assert k is not None
    before = ok[ok.epoch_last < 35]
    after = ok[ok.epoch_first >= 35]
    assert len(before) >= 2 and len(after) >= 2, groups[["epoch_first", "epoch_last", "offset", "flag"]]
    assert np.all(np.abs(before.offset) < 4 * before.offset_err + 0.02)
    assert np.all(np.abs(after.offset - 0.6) < 4 * after.offset_err + 0.02)


def test_noise_only_gives_nothing():
    groups, k, _, _ = _grouped(lambda n: 0 * n, rp=0.0, seed=5)
    assert k is None, groups[["epoch", "flag", "dchi2", "dchi2_null"]]


def test_lone_dip_not_a_group():
    """One deep dip in noise must not make its group "ok" (it would be a timing at its position)."""
    lone = lambda t: -2e-3 * (np.abs(t - 412.3) < 0.12)
    groups, k, _, _ = _grouped(lambda n: 0 * n, rp=0.0, extra=lone, seed=6)
    hit = groups[(groups.flag == "ok")]
    assert len(hit) == 0, groups[["epoch", "flag", "dchi2", "max_share"]]


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print(f"{name}: ok")
