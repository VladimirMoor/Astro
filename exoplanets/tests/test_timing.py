"""Injection-recovery check of the timing pipeline on synthetic Kepler-like data.

    .venv/bin/python -m pytest tests/  (or run this file directly)
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from ttv.lightcurve import KEPLER_LONG_CADENCE
from ttv.model import TransitTemplate
from ttv.oc import fit_linear_ephemeris
from ttv.timing import measure_transit_times


def synthetic(ttv, period=20.0, t0=5.0, noise=250e-6, seed=1):
    """Kepler-cadence light curve with one transit per epoch shifted by ttv(epoch) days, plus a slow trend."""
    rng = np.random.default_rng(seed)
    time = np.arange(0.0, 1400.0, KEPLER_LONG_CADENCE)
    time = time[(time % 93.0) > 3.0]                                   # quarter-like gaps
    template = TransitTemplate(period, rp=0.04, a=25.0, b=0.3)
    flux = np.ones_like(time)
    epochs = np.arange(0, int(time.max() / period) + 1)
    true_tc = t0 + period * epochs + ttv(epochs)
    for tc in true_tc:
        flux *= template(time - tc)
    trend = 1 + 2e-3 * np.sin(2 * np.pi * time / 37.0)
    flux_flat = flux + rng.normal(0, noise, time.size)
    return time, flux_flat * trend, flux_flat, template, epochs, true_tc


def _recover(ttv, **kwargs):
    time, flux, flux_flat, template, epochs, true_tc = synthetic(ttv)
    res = measure_transit_times(time, flux, flux_flat, template, 20.0, 5.0, template.duration, **kwargs)
    ok = res[res.flag == "ok"]
    err = ok.tc.values - true_tc[ok.epoch.values]
    return ok, err


def test_small_ttv_precision():
    ok, err = _recover(lambda n: 10 / 1440 * np.sin(2 * np.pi * n / 15))
    assert len(ok) > 50
    pull = err / ok.tc_err.values
    assert np.abs(pull).max() < 4.5, "timing error far outside its error bar"
    assert 0.7 < np.std(pull) < 1.4, "error bars badly calibrated"


def test_day_scale_ttv_recovered():
    """Shifts of +-0.5 d (12 h) must be found, not lost as 'missing' transits."""
    ok, err = _recover(lambda n: 0.5 * np.sin(2 * np.pi * n / 12))
    assert len(ok) > 50
    assert np.abs(err / ok.tc_err.values).max() < 4.5


def test_narrow_window_misses_day_scale_ttv():
    """The same data with a +-2 h window loses most shifted transits: the failure mode the project is about."""
    ok, err = _recover(lambda n: 0.5 * np.sin(2 * np.pi * n / 12), search_halfwidth=2 / 24)
    assert len(ok) < 40 or np.abs(err).max() > 0.1


def test_sensitivity_dropout_flagged_as_step():
    """A Kepler-like sudden drop with exponential recovery must not pass as a transit."""
    rng = np.random.default_rng(3)
    time = np.arange(0.0, 40.0, KEPLER_LONG_CADENCE)
    template = TransitTemplate(20.0, rp=0.04, a=25.0, b=0.3)
    flux = 1 + rng.normal(0, 250e-6, time.size)
    t_drop = 14.3
    flux -= np.where(time >= t_drop, 2.5e-3 * np.exp(-(time - t_drop) / 0.2), 0.0)
    res = measure_transit_times(time, flux, flux, template, 20.0, 5.0, template.duration)
    row = res[np.abs(res.tc - t_drop) < 1.0]
    assert len(row) == 1 and row.flag.iloc[0] == "step", res[["tc", "dchi2", "dchi2_step", "flag"]]


def test_linear_ephemeris():
    epoch = np.arange(50)
    tc = 3.0 + 7.5 * epoch
    t0, period, _, _ = fit_linear_ephemeris(epoch, tc, np.full(50, 1e-3))
    assert abs(t0 - 3.0) < 1e-9 and abs(period - 7.5) < 1e-9


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print(f"{name}: ok")
