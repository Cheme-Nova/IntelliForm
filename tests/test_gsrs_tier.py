"""FDA GSRS tier of the ingredient lookup (network calls mocked)."""
import pytest

from modules import gsrs, pubchem


@pytest.fixture(autouse=True)
def _clean_caches():
    pubchem._CACHE.clear(); gsrs._CACHE.clear()
    yield
    pubchem._CACHE.clear(); gsrs._CACHE.clear()


XANTHAN_SEARCH = {"content": [
    {"_name": "Gadoxanum", "approvalID": "49HMY3U54K", "substanceClass": "structurallyDiverse",
     "uuid": "gad", "_names": {"url": "names-gad"}},
    {"_name": "XANTHAN GUM", "approvalID": "TTV12P4NEE", "substanceClass": "structurallyDiverse",
     "uuid": "xan", "_names": {"url": "names-xan"}},
]}


def _fake_get(url):
    if "search" in url:
        return XANTHAN_SEARCH if "XANTHAN" in url else {"content": []}
    if url == "names-gad":
        return [{"name": "GADOLINIUM XANTHAN GUM COMPLEX"}, {"name": "GADOXANUM [USAN]"}]
    if url.endswith("(xan)/codes"):
        return [{"codeSystem": "CAS", "code": "11138-66-2", "type": "PRIMARY"},
                {"codeSystem": "ECHA (EC/EINECS)", "code": "234-394-2", "type": "PRIMARY"}]
    raise AssertionError(url)


def test_gsrs_takes_only_an_exact_name_match(monkeypatch):
    monkeypatch.setattr(gsrs, "_get", _fake_get)
    rec = gsrs.lookup("Xanthan Gum")
    assert rec.unii == "TTV12P4NEE" and rec.cas == "11138-66-2" and rec.ec == "234-394-2"
    assert gsrs.lookup("Alkyl Polyglucoside") is None


def test_lookup_falls_back_to_gsrs_for_polymers(monkeypatch):
    monkeypatch.setattr(gsrs, "_get", _fake_get)
    monkeypatch.setattr(pubchem, "_get_compounds", lambda q: [])
    r = pubchem.lookup("Xanthan Gum (food grade)")
    assert r.error is None and r.identity_source == "gsrs"
    assert r.unii == "TTV12P4NEE" and r.cas == "11138-66-2" and r.substance_type == "uvcb/polymer"


def test_uvcb_with_pubchem_structure_is_marked_representative(monkeypatch):
    class C:
        cid, synonyms, molecular_weight = 1, ["97281-47-5"], "758.1"
        isomeric_smiles, iupac_name, molecular_formula, inchikey = "C", "pc", "C42H80NO8P", "K"
    monkeypatch.setattr(pubchem, "_get_compounds", lambda q: [C()])
    monkeypatch.setattr(gsrs, "lookup", lambda q: None)
    r = pubchem.lookup("Lecithin (food grade)")
    assert r.cid == 1 and "representative constituent" in r.structure_note


def test_gsrs_network_error_is_not_cached(monkeypatch):
    monkeypatch.setattr(pubchem, "_get_compounds", lambda q: [])
    def down(q):
        raise RuntimeError("GSRS timeout")
    monkeypatch.setattr(gsrs, "lookup", down)
    r = pubchem.lookup("Xanthan Gum")
    assert r.gsrs_error and "Xanthan Gum" not in pubchem._CACHE
