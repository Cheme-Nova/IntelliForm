"""The per-vertical regulatory report screens; it must not award compliance."""
import re

import pandas as pd
import pytest

from modules.vertical_regulatory import generate_vertical_regulatory_report

DB = pd.read_csv("data/ingredients_db.csv")
# Water plus a mild bio-based surfactant clears every screen, so every
# "no issues found" label is emitted.
CLEAN_BLEND = {"Water": 90.0, "Alkyl Glucoside (industrial C8-C16)": 10.0}
CLAIM = re.compile(r"\b(?:compliant|ready|claim supportable)\b|\bcredit\b", re.IGNORECASE)


@pytest.mark.parametrize("vertical", ["personal_care", "industrial", "agricultural", "pharmaceutical",
                                      "food", "fabric_laundry", "paint_coatings"])
def test_report_labels_do_not_claim_compliance(vertical):
    report = generate_vertical_regulatory_report(CLEAN_BLEND, DB, vertical)
    for label in list(report.certifications) + list(report.passes):
        assert not CLAIM.search(label), f"{vertical}: {label}"


def test_industrial_reach_label_says_registration_is_unverified():
    report = generate_vertical_regulatory_report(CLEAN_BLEND, DB, "industrial")
    reach = [c for c in report.certifications if c.startswith("REACH")]
    assert reach and "to be verified" in reach[0]
