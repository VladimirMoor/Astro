"""Masking eclipses of an eclipsing binary host (e.g. circumbinary planets)."""

import numpy as np


def eclipse_mask(time, period, t_primary, t_secondary=None, half_width=0.15):
    """True for points inside primary/secondary eclipses (+-half_width days)."""
    mask = np.zeros_like(time, dtype=bool)
    for t_ecl in (t_primary, t_secondary):
        if t_ecl is None:
            continue
        phase = (time - t_ecl + 0.5 * period) % period - 0.5 * period
        mask |= np.abs(phase) <= half_width
    return mask
