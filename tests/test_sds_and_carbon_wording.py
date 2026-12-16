"""Generated SDS and carbon page wording must not imply review or compliance."""
import json
from pathlib import Path

import pandas as pd
import pytest

from modules.sds_generator import SDS_DRAFT_NOTICE, generate_sds, sds_to_json, sds_to_pdf

DB = pd.read_csv("data/ingredients_db.csv")
BLEND = {"Water": 88.0, "Methyl Soyate": 10.0, "Sodium Citrate": 2.0}


def test_sds_is_marked_as_an_unreviewed_draft():
    data = json.loads(sds_to_json(generate_sds(BLEND, DB, vertical="industrial")))
    text = json.dumps(data)
    assert "Safety & Regulatory Team" not in text
    assert SDS_DRAFT_NOTICE in text
    assert "reviewed by a qualified person" in SDS_DRAFT_NOTICE


def test_sds_pdf_still_builds():
    pytest.importorskip("reportlab")
    pdf = sds_to_pdf(generate_sds(BLEND, DB, vertical="industrial"))
    assert pdf[:4] == b"%PDF"


@pytest.mark.parametrize("path, banned", [
    ("web/src/pages/Carbon.jsx", ["CBAM-compliant", "ready for submission"]),
    ("web/src/pages/SDS.jsx", ["Generate a GHS EU CLP"]),
    ("app.py", ["GHS-compliant SDS"]),
])
def test_ui_wording_makes_no_compliance_claim(path, banned):
    src = Path(path).read_text()
    for phrase in banned:
        assert phrase not in src
