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


def test_low_snr_transits_are_not_steps():
    """At per-transit S/N ~ 8 a step fits a real transit nearly as well; that alone must not reject it."""
    time, flux, flux_flat, template, epochs, true_tc = synthetic(lambda n: 0 * n, noise=600e-6)
    res = measure_transit_times(time, flux, flux_flat, template, 20.0, 5.0, template.duration)
    assert (res.flag == "step").sum() <= 1, res.flag.value_counts()


def _flagged(ttv, extra=None):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
    from measure_oc import flag_displaced
    from ttv.anomaly import oc_metrics
    from ttv.oc import o_minus_c
    time, flux, flux_flat, template, epochs, true_tc = synthetic(ttv)
    if extra is not None:
        flux, flux_flat = flux * extra(time), flux_flat * extra(time)
    res = measure_transit_times(time, flux, flux_flat, template, 20.0, 5.0, template.duration)
    res["oc"] = o_minus_c(res.epoch, res.tc, 5.0, 20.0)
    flag_displaced(res, time, flux, template, 5.0, 20.0, template.duration)
    return res, oc_metrics(res, 20.0, template.duration)


def test_real_shifts_are_kept():
    """A jump of the transit times, or one transit moved by 0.8 d, must stay "ok" (the target of the project)."""
    res, m = _flagged(lambda n: np.where(n >= 35, 0.6, 0.0))
    assert m["category"] == "large" and (res.flag == "second_event").sum() == 0, res.flag.value_counts()
    res, m = _flagged(lambda n: np.where(n == 30, 0.8, 0.0))
    assert res.loc[res.epoch == 30, "displaced"].iloc[0], res[res.epoch == 30]


def test_interleaved_second_eclipse():
    """Two similar eclipses 3.7 d apart (eccentric binary, not P/2): a window that picks either one
    must not turn into a large O-C."""
    second = TransitTemplate(20.0, rp=0.041, a=25.0, b=0.3)
    rng = np.random.default_rng(7)
    deeper = rng.random(80) < 0.4                       # epochs where the second eclipse is a bit deeper
    def extra(t):
        n = np.round((t - 8.7) / 20.0).astype(int)
        f = second(t - (8.7 + 20.0 * n))
        return np.where(deeper[np.clip(n, 0, 79)], f, 1.0 - (1.0 - f) * 0.9)
    res, m = _flagged(lambda n: 0 * n, extra)
    assert m["category"] in ("linear", "half_period_mix"), (m["category"], res.flag.value_counts())


def test_local_terms_chunks_match():
    """Chunking the trial grid (to bound memory) must not change the result."""
    import ttv.timing as timing
    time, flux, flux_flat, template, epochs, true_tc = synthetic(lambda n: 0 * n)
    sel = np.abs(time - true_tc[3]) < 3.0
    t, f = time[sel], flux[sel]
    grid = np.arange(true_tc[3] - 1.0, true_tc[3] + 1.0, 0.002)
    use = np.ones(len(t), dtype=bool)
    full = timing.local_terms(t, f, template, grid, 1.0, KEPLER_LONG_CADENCE, 0.6, use)
    saved = timing.MAX_CELLS
    try:
        timing.MAX_CELLS = 500
        parts = timing.local_terms(t, f, template, grid, 1.0, KEPLER_LONG_CADENCE, 0.6, use)
    finally:
        timing.MAX_CELLS = saved
    assert np.allclose(full[0], parts[0]) and np.allclose(full[1], parts[1])


def test_spike_mask_keeps_transits():
    """Junk cadences at -50% are cut; no point of a deep, short transit is (10-min bins, 1% depth)."""
    from ttv.lightcurve import spike_mask
    rng = np.random.default_rng(5)
    time = np.arange(0.0, 20.0, 600 / 86400)
    template = TransitTemplate(5.0, rp=0.1, a=12.0, b=0.0, exp_time=600 / 86400)
    flux = template(time - 2.5) * template(time - 7.5) + rng.normal(0, 1e-3, time.size)
    flux[[300, 1500, 1501]] -= 0.5
    cut = spike_mask(flux, template.depth)
    in_transit = (np.abs(time - 2.5) < 0.1) | (np.abs(time - 7.5) < 0.1)
    assert cut[[300, 1500, 1501]].all() and not cut[in_transit].any(), np.flatnonzero(cut)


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
