"""Deck statuses of scripts/classify_test_suite.py."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import classify_test_suite as classify  # noqa: E402

EXCLUDED = {"beampic": "iterative solver"}
NOT_STORED = {"hueeber2": "2.1 MB input"}


def status(name, check_error):
    return classify.status_of(name, check_error, EXCLUDED, NOT_STORED)


def test_a_deck_that_passes_check_mode_is_in_scope():
    assert status("beam8p", None) == ("in-scope", "")


def test_an_excluded_deck_keeps_its_reason():
    assert status("beampic", None) == ("excluded", "iterative solver")


def test_a_supported_deck_listed_as_not_stored_is_not_stored_with_its_reason():
    assert status("hueeber2", None) == ("not-stored", "2.1 MB input")


def test_a_listed_deck_stays_unsupported_until_ccx_rs_accepts_it():
    error = "unsupported keyword *CONTACTPAIR"
    assert status("hueeber2", error) == ("unsupported", error)


def test_the_summary_counts_the_not_stored_decks(tmp_path, monkeypatch):
    monkeypatch.setattr(classify, "CLASSIFICATION", tmp_path / "classification.txt")
    classify.write_classification(
        [
            ("beam8p", "in-scope", ""),
            ("hueeber2", "not-stored", "2.1 MB input"),
            ("hueeber3", "not-stored", "2.1 MB input"),
            ("shell1", "unsupported", "unsupported keyword *SHELLSECTION"),
        ],
        set(),
    )
    lines = (tmp_path / "classification.txt").read_text().splitlines()
    assert lines[1] == "# decks: 4  in-scope: 1  excluded: 0  not-stored: 2  unsupported: 1"
    assert "hueeber2\tnot-stored\t2.1 MB input" in lines
