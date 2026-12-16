"""The chromatogram downsample.

This is the function that silently wrote 96 all-zero traces: it seeded the
accumulator with NaN, and np.maximum(nan, v) is nan. These tests check the
VALUES, not just the shape, because the shape was right the whole time.
"""

import numpy as np

from d2b.waters import _resample


def test_keeps_the_peak_height():
    x = np.linspace(0, 5, 12001)
    y = np.full_like(x, 100.0)
    y[3000] = 1_000_000.0
    out = _resample(x, y, np.linspace(0, 5, 900))
    assert out.max() == 1_000_000.0          # a max-per-bin, not an average
    assert out.min() == 100.0                # and the baseline survives


def test_never_returns_all_zeros_for_real_signal():
    x = np.linspace(0, 5, 12001)
    y = np.abs(np.sin(x * 7)) * 5e5 + 1000
    out = _resample(x, y, np.linspace(0, 5, 900))
    assert np.count_nonzero(out) == len(out)
    assert out.max() > 1e5


def test_negative_baseline_is_preserved():
    # Detector drift goes below zero; clamping it would hide the drift.
    x = np.linspace(0, 5, 2000)
    y = np.full_like(x, -1200.0)
    y[1000] = 5000.0
    out = _resample(x, y, np.linspace(0, 5, 300))
    assert out.min() == -1200.0
    assert out.max() == 5000.0


def test_gaps_carry_forward_instead_of_dropping_to_zero():
    x = np.array([0.0, 1.0, 2.0, 3.0, 4.0, 5.0])
    y = np.array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
    out = _resample(x, y, np.linspace(0, 5, 20))
    assert out[0] == 1.0
    assert np.all(np.diff(out) >= 0)          # monotone in, monotone out
    assert out[-1] == 6.0


def test_empty_input_is_zeros_not_a_crash():
    out = _resample(np.array([]), np.array([]), np.linspace(0, 5, 50))
    assert out.shape == (50,)
    assert out.max() == 0.0
