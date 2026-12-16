"""The single definition of dr, and that both callers really use it.

The report once carried two: the plate-map tooltip showed a dr of 10.3 for
a pair 2.9 minutes apart while the diastereoselectivity section said no dr
could be given for that well.
"""

import numpy as np
import pandas as pd
import pytest

from d2b import analysis


def _peaks(rows):
    """rows: (well, rt, area) or (well, rt, area, species)."""
    recs = []
    for r in rows:
        w, rt, a = r[0], r[1], r[2]
        recs.append({"plate_id": "P001", "well": w, "reaction_id": f"P001-{w}",
                     "species": r[3] if len(r) > 3 else "product",
                     "rt_min": rt, "area_uv": a})
    return pd.DataFrame(recs)


def test_resolved_pair_gives_major_over_minor():
    out = analysis.dr_of_group(_peaks([("A1", 3.40, 1000), ("A1", 3.55, 250)]))
    assert out["dr"] == pytest.approx(4.0)
    assert out["dr_class"] == "resolved"
    assert out["rt_major"] == 3.40          # major is the LARGER peak


def test_dr_is_never_inverted():
    # Same well, rows the other way round: dr must not become 0.25.
    out = analysis.dr_of_group(_peaks([("A1", 3.55, 250), ("A1", 3.40, 1000)]))
    assert out["dr"] == pytest.approx(4.0)


def test_pair_too_far_apart_reports_no_dr():
    out = analysis.dr_of_group(_peaks([("A1", 1.20, 1000), ("A1", 4.10, 100)]))
    assert np.isnan(out["dr"])
    assert out["dr_class"] == "rt_implausible"
    assert out["delta_rt_min"] == pytest.approx(2.90)


def test_single_peak_and_no_peak():
    one = analysis.dr_of_group(_peaks([("A1", 3.40, 1000)]))
    assert np.isnan(one["dr"]) and one["dr_class"] == "single_peak"
    none = analysis.dr_of_group(_peaks([]).assign())
    assert none["dr_class"] == "none" and none["n_diastereomer_peaks"] == 0


def test_zero_area_minor_does_not_divide_by_zero():
    out = analysis.dr_of_group(_peaks([("A1", 3.40, 1000), ("A1", 3.50, 0)]))
    assert np.isnan(out["dr"])


def test_build_results_and_diastereomers_never_disagree():
    peaks = _peaks([
        ("A1", 3.40, 1000), ("A1", 3.55, 250),    # resolved
        ("A2", 1.20, 900), ("A2", 4.10, 90),      # too far apart
        ("A3", 2.00, 500),                        # single peak
    ])
    reactions = pd.DataFrame(
        [{"plate_id": "P001", "well": w, "reaction_id": f"P001-{w}"}
         for w in ("A1", "A2", "A3")]
    )
    res = analysis.build_results(peaks, reactions, product_species=("product",))
    dr_tbl = analysis.diastereomers(peaks, res)
    merged = res[["well", "dr"]].merge(dr_tbl[["well", "dr", "dr_class"]],
                                       on="well", suffixes=("_res", "_dr"))
    for rec in merged.to_dict("records"):
        both_nan = pd.isna(rec["dr_res"]) and pd.isna(rec["dr_dr"])
        assert both_nan or rec["dr_res"] == pytest.approx(rec["dr_dr"]), rec
    assert pd.isna(merged.loc[merged.well == "A2", "dr_res"]).all()


def test_dr_counts_adducts_of_the_same_product_as_the_same_compound():
    """build_results once used only "product" while diastereomers used all
    four species, so the two columns ranked different peaks as the major."""
    peaks = _peaks([
        ("A1", 3.40, 200, "product"),
        ("A1", 3.52, 800, "product_Na"),
    ])
    reactions = pd.DataFrame([{"plate_id": "P001", "well": "A1",
                               "reaction_id": "P001-A1"}])
    res = analysis.build_results(peaks, reactions, product_species=("product",))
    dr_tbl = analysis.diastereomers(peaks, res)
    assert res["dr"].iloc[0] == pytest.approx(4.0)
    assert dr_tbl["dr"].iloc[0] == pytest.approx(4.0)
