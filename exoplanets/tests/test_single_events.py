"""Single-event search and chain linking on synthetic Kepler-like data.

    .venv/bin/python tests/test_single_events.py
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from ttv.chains import link_events
from ttv.lightcurve import KEPLER_LONG_CADENCE
from ttv.model import TransitTemplate
from ttv.single_events import find_events


def light_curve(transits=(), noise=300e-6, seed=2, span=1400.0, dropout=None):
    """Kepler cadence, quarter-like gaps, a slow trend; transits: (tc, depth, duration_h)."""
    rng = np.random.default_rng(seed)
    time = np.arange(0.0, span, KEPLER_LONG_CADENCE)
    time = time[(time % 93.0) > 3.0]
    flux = np.ones_like(time)
    for tc, depth, dur_h in transits:
        a = 200.0 * 8.0 / dur_h
        tm = TransitTemplate(200.0, np.sqrt(depth) * 1.1, a, 0.3)
        flux *= 1.0 - (1.0 - tm(time - tc)) * depth / tm.depth
    if dropout is not None:
        flux -= np.where(time >= dropout, 2.0e-3 * np.exp(-(time - dropout) / 0.2), 0.0)
    flat = flux + rng.normal(0, noise, time.size)
    return time, flat * (1 + 2e-3 * np.sin(2 * np.pi * time / 37.0)), flat


def test_noise_gives_few_events():
    time, flux, flat = light_curve()
    events, n_bumps = find_events(time, flux, flat)
    n_ok = int((events.flag == "ok").sum()) if len(events) else 0
    assert n_ok <= 2 and n_bumps <= 2, (n_ok, n_bumps, events)


def test_single_transits_found():
    truth = [(150.3, 1500e-6, 4.0), (402.7, 1200e-6, 8.0), (777.1, 2000e-6, 12.0), (1201.9, 1500e-6, 6.0)]
    time, flux, flat = light_curve(truth)
    events, _ = find_events(time, flux, flat)
    ok = events[events.flag == "ok"]
    for tc, depth, dur in truth:
        hit = ok[np.abs(ok.tc - tc) < 0.1]
        assert len(hit) == 1, (tc, events[["tc", "duration_h", "snr", "depth_ppm", "flag"]])
        assert 0.5 < hit.depth_ppm.iloc[0] / (depth * 1e6) < 1.5, hit
    assert len(ok) <= len(truth) + 2


def test_variable_period_chain():
    """Transits every ~80 d, each shifted by up to +-1.5 d (circumbinary-like): one chain."""
    rng = np.random.default_rng(4)
    tcs = 40.0 + 80.0 * np.arange(17) + rng.uniform(-1.5, 1.5, 17)
    time, flux, flat = light_curve([(tc, 1000e-6, 6.0) for tc in tcs])
    observed = [tc for tc in tcs if np.min(np.abs(time - tc)) < 0.05]
    events, _ = find_events(time, flux, flat)
    chains = link_events(events)
    assert len(chains), events
    best = chains.iloc[0]
    assert abs(best.period - 80.0) < 1.0 and best.n_events >= len(observed) - 2, (best, len(observed))
    assert best.oc_max_d > 0.5                                   # the drift is kept, not smoothed away


def test_dropout_is_not_an_event():
    time, flux, flat = light_curve(dropout=500.37)
    events, _ = find_events(time, flux, flat)
    near = events[np.abs(events.t0_coarse - 500.37) < 1.0]
    assert not (near.flag == "ok").any(), near


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print(f"{name}: ok")
