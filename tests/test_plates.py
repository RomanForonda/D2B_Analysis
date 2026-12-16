"""Plate and well identity.

Everything joins on these two strings. A mismatch here does not crash: it
produces an empty join, which looks like a plate where nothing reacted.
"""

import pandas as pd
import pytest

from d2b import plates


@pytest.mark.parametrize("a,b", [("P1", "P001"), ("P01", "P1"), ("p001", "P1")])
def test_leading_zeros_are_the_same_plate(a, b):
    assert plates.same_plate(a, b)


@pytest.mark.parametrize("a,b", [("P1", "P2"), ("P001", "P002"), ("P1", "P10")])
def test_different_numbers_are_different_plates(a, b):
    assert not plates.same_plate(a, b)


@pytest.mark.parametrize("name", ["layout_P001.xlsx", "reagents_master_P1.xlsx",
                                  "P01.xlsx", "P1_layout.xlsx"])
def test_workbook_names_match_their_plate(name):
    assert plates.name_matches_plate(name, "P1")


@pytest.mark.parametrize("name", ["P96_layout_1.xlsx", "layout_P002.xlsx",
                                  "reagents_master_P12.xlsx"])
def test_unrelated_workbooks_do_not_match(name):
    # P96_layout_1 must NOT match P1: picking up the wrong workbook would
    # silently analyse one plate's data against another's design.
    assert not plates.name_matches_plate(name, "P1")


def test_wells_sort_down_the_plate_not_alphabetically():
    df = pd.DataFrame({"well": ["A10", "B2", "A1", "A2", "H12", "A12"]})
    assert list(plates.sort_by_well(df)["well"]) == \
        ["A1", "A2", "A10", "A12", "B2", "H12"]


def test_sort_by_well_tolerates_a_missing_column():
    df = pd.DataFrame({"other": [1, 2]})
    assert plates.sort_by_well(df).equals(df)


@pytest.mark.parametrize("spelling", ["A1", "a1", "A01", "a01"])
def test_well_spellings_normalise_to_one_form(spelling):
    assert plates.parse_well(spelling) == (0, 0)


def test_nonsense_well_raises_rather_than_guessing():
    with pytest.raises(ValueError):
        plates.parse_well("Z99x")
