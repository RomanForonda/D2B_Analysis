"""Reading Waters run names and integrating a UV trace.

Synthetic traces with areas known in closed form, so a change in the
integration shows up as a number rather than as a prettier picture.
"""

import numpy as np
import pandas as pd
import pytest

from d2b import waters


@pytest.mark.parametrize("name,well", [
    ("MHC_RFS_KK_I_P01_A1.RAW", "A1"),
    ("MHC_RFS_KK_I_P01_H12.RAW", "H12"),
    ("MHC_RFS_KK_I_P01_a01.RAW", "A1"),      # zero padded and lower case
    ("anything_at_all_D5.RAW", "D5"),
])
def test_well_is_read_from_the_end_of_the_run_name(name, well):
    assert waters.well_from_name(name) == well


@pytest.mark.parametrize("name", ["P01_blank.RAW", "no_well_here.RAW",
                                  "MHC_P01_Z9.RAW"])
def test_a_run_with_no_recognisable_well_returns_none(name):
    # None is right: these are blanks and standards, not plate wells.
    assert waters.well_from_name(name) is None


def _gaussian_trace(centres, heights, width=0.02, n=12001, t_end=5.0):
    t = np.linspace(0, t_end, n)
    y = np.zeros_like(t)
    for c, h in zip(centres, heights):
        y += h * np.exp(-0.5 * ((t - c) / width) ** 2)
    return t, y


def test_two_clean_peaks_are_found_with_the_right_area_ratio():
    t, y = _gaussian_trace([2.0, 3.0], [1.0e6, 2.5e5])
    peaks = waters.integrate_uv(t, y, min_snr=8, min_width_s=0.6)
    assert len(peaks) == 2
    peaks = peaks.sort_values("rt_min")
    assert peaks["rt_min"].iloc[0] == pytest.approx(2.0, abs=0.01)
    assert peaks["rt_min"].iloc[1] == pytest.approx(3.0, abs=0.01)
    ratio = peaks["area_uv"].iloc[0] / peaks["area_uv"].iloc[1]
    assert ratio == pytest.approx(4.0, rel=0.15)   # same width, 4x the height


def test_a_tall_peak_does_not_swallow_a_small_neighbour():
    # The failure this guards against: boundaries walked outward from the
    # apex ran into the next peak and reported one peak instead of two.
    t, y = _gaussian_trace([3.70, 3.82], [2.0e6, 6.0e4])
    peaks = waters.integrate_uv(t, y, min_snr=5, min_width_s=0.2)
    assert len(peaks) == 2, "the small neighbour was absorbed"
    assert peaks["area_uv"].min() > 0


def test_a_flat_trace_yields_no_peaks_rather_than_noise():
    t = np.linspace(0, 5, 12001)
    peaks = waters.integrate_uv(t, np.full_like(t, 500.0), min_snr=8)
    assert len(peaks) == 0


def test_saturation_is_an_absolute_threshold_not_the_well_maximum():
    # Flagging relative to each well's own tallest peak marked all 96.
    t, low = _gaussian_trace([2.0], [1.0e5])
    t, high = _gaussian_trace([2.0], [waters.SATURATION_COUNTS * 1.2])
    assert not waters.integrate_uv(t, low, min_snr=8)["saturated"].any()
    assert waters.integrate_uv(t, high, min_snr=8)["saturated"].all()


def test_expected_masses_are_keyed_by_well_and_species():
    reactions = pd.DataFrame([{
        "plate_id": "P001", "well": "A1", "reaction_id": "P001-A1",
        "mz_M+H": 314.2, "mz_M+H_-H2O": 296.2,
        "mz_M+H_-2H2O": 278.2, "mz_M+Na": 336.2,
    }])
    out = waters.expected_masses(reactions)
    assert out["A1"]["product"] == pytest.approx(314.2)
    assert out["A1"]["product_Na"] == pytest.approx(336.2)
