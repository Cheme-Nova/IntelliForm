"""
modules/pubchem.py
PubChem chemical identity enrichment for IntelliForm.

Uses pubchempy (PubChem PUG REST API) to fetch CAS numbers, SMILES,
molecular weight, and molecular formula for ingredient names.

Free public API — no key required.
Reference: Kim et al., J Cheminformatics 2015, doi:10.1186/s13321-015-0060-4
"""
from __future__ import annotations

import re
import time
import logging
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from typing import Dict, Optional

logger = logging.getLogger(__name__)

_CACHE: Dict[str, tuple] = {}
_CACHE_TTL = 7 * 24 * 3600   # 7 days
_MAX_WORKERS = 8

_CAS_RE = re.compile(r'^\d{2,7}-\d{2}-\d$')
_RETRIES = 3            # for PubChem "ServerBusy" / 503 responses
_RETRY_BACKOFF_S = 0.5

# Substances with no single structure (polymers, gums, ethoxylates, natural
# mixtures: UVCBs). PubChem has no compound record for most of them, and where
# it returns one (lecithin) it is one representative constituent, not the
# substance. They need a substance-registry record (FDA GSRS / EU CosIng).
_UVCB_RE = re.compile(
    r"gum|lecithin|glucoside|polyglucos|polyglycos|cellulose|starch|carrageenan|alginate|pectin|"
    r"chitosan|carbomer|crosspolymer|acrylates|dimethicone|siloxane|polyquaternium|peg-|ppg-|"
    r"-eth-?\d|laureth|pareth|ceteareth|steareth|polysorbate|ethoxylate|extract|oil\b|butter|wax|"
    r"ferment|hydrolyzed|protein|enzyme|lipase|amylase|protease|cellulase|polyglyceryl", re.I)


@dataclass
class PubChemResult:
    name: str
    cid: Optional[int] = None
    cas: Optional[str] = None
    smiles: Optional[str] = None
    iupac_name: Optional[str] = None
    molecular_formula: Optional[str] = None
    molecular_weight: Optional[float] = None
    inchikey: Optional[str] = None
    error: Optional[str] = None
    # The name actually sent to PubChem (grade tags stripped, abbreviations expanded)
    query: Optional[str] = None
    # "mono-constituent" or "uvcb/polymer" (structure is at most a representative constituent)
    substance_type: Optional[str] = None
    # FDA GSRS tier (modules.gsrs)
    unii: Optional[str] = None
    gsrs_name: Optional[str] = None
    gsrs_substance_class: Optional[str] = None
    ec: Optional[str] = None
    identity_source: Optional[str] = None     # "pubchem" | "gsrs" | "pubchem+gsrs"
    structure_note: Optional[str] = None
    gsrs_error: Optional[str] = None


def _is_transient(exc: Exception) -> bool:
    msg = str(exc)
    return "503" in msg or "ServerBusy" in msg or "timed out" in msg.lower()


def _get_compounds(query: str):
    import pubchempy as pcp
    for attempt in range(_RETRIES):
        try:
            return pcp.get_compounds(query, "name")
        except Exception as exc:
            if not _is_transient(exc) or attempt == _RETRIES - 1:
                raise
            time.sleep(_RETRY_BACKOFF_S * 2 ** attempt)


def lookup(name: str) -> PubChemResult:
    """Look up one ingredient by name. Results are in-process cached for 7 days.

    Tier 1: PubChem by the name as given, then by its substance key (grade tags
    stripped, abbreviations expanded). Tier 2: FDA GSRS (modules.gsrs) when
    PubChem has nothing or the name is a polymer / UVCB, for which a PubChem
    structure is at most one representative constituent. A GSRS record gives
    the UNII, substance class and CAS/EC. Transient errors are never cached.
    """
    now = time.time()
    if name in _CACHE:
        ts, result = _CACHE[name]
        if now - ts < _CACHE_TTL:
            return result

    from modules.substance_registry import substance_key
    queries = [name]
    normalized = substance_key(name)
    if normalized and normalized != name.strip().lower():
        queries.append(normalized)
    uvcb = bool(_UVCB_RE.search(name))
    stype = "uvcb/polymer" if uvcb else "mono-constituent"

    transient = False
    result = PubChemResult(name=name, query=queries[-1], substance_type=stype)
    try:
        compounds, query = None, name
        for query in queries:
            compounds = _get_compounds(query)
            if compounds:
                break
        result.query = query
        if compounds:
            c = compounds[0]
            try:
                mw = float(c.molecular_weight) if c.molecular_weight else None
            except (TypeError, ValueError):
                mw = None
            result.cid = c.cid
            result.cas = next((s for s in (c.synonyms or []) if _CAS_RE.match(s)), None)
            result.smiles = c.isomeric_smiles
            result.iupac_name = c.iupac_name
            result.molecular_formula = c.molecular_formula
            result.molecular_weight = mw
            result.inchikey = c.inchikey
            result.identity_source = "pubchem"
        else:
            result.error = "not found"
    except Exception as exc:
        logger.debug(f"[pubchem] lookup failed for {name!r}: {exc}")
        result.error = str(exc)
        transient = True

    if result.cid is None or uvcb:
        _gsrs_tier(result, queries)
        transient = transient and result.unii is None
        if result.gsrs_error:
            transient = True

    if uvcb and result.smiles and result.unii is None and not result.structure_note:
        result.structure_note = ("PubChem structure is one representative constituent of a UVCB "
                                 "substance; no exact GSRS record matched (name the source or grade, "
                                 "e.g. soybean lecithin)")
    if result.cid is None and result.unii is None and result.error == "not found" and uvcb:
        result.error = "no single structure: polymer / UVCB substance with no GSRS record found"
    if not transient:
        _CACHE[name] = (now, result)
    return result


def _gsrs_tier(result: PubChemResult, queries) -> None:
    """Fill UNII / class / CAS / EC from GSRS into result, in place."""
    try:
        from modules import gsrs
        rec = None
        for q in reversed(queries):          # normalised name first
            rec = gsrs.lookup(q)
            if rec is not None:
                break
    except Exception as exc:
        logger.debug(f"[gsrs] lookup failed for {result.name!r}: {exc}")
        result.gsrs_error = str(exc)
        return
    if rec is None:
        return
    result.unii, result.gsrs_name, result.gsrs_substance_class = rec.unii, rec.name, rec.substance_class
    result.ec = rec.ec
    if rec.cas and (result.cas is None or rec.substance_class != "chemical"):
        result.cas = rec.cas
    if rec.substance_class == "chemical":
        result.substance_type = "mono-constituent"
    else:
        result.substance_type = "uvcb/polymer"
        if result.smiles:
            result.structure_note = ("PubChem structure is one representative constituent; "
                                     f"the substance is GSRS {rec.substance_class} {rec.unii}")
    result.identity_source = "gsrs" if result.cid is None else "pubchem+gsrs"
    result.error = None


def enrich_blend(blend: dict) -> Dict[str, dict]:
    """
    Parallel PubChem lookup for all ingredients in a blend.

    Args:
        blend: {ingredient_name: weight_percent}

    Returns:
        {ingredient_name: PubChemResult fields as dict}
    """
    names = list(blend.keys())
    results: Dict[str, PubChemResult] = {}

    with ThreadPoolExecutor(max_workers=min(_MAX_WORKERS, len(names) or 1)) as ex:
        futures = {ex.submit(lookup, name): name for name in names}
        for future in as_completed(futures):
            name = futures[future]
            try:
                results[name] = future.result()
            except Exception as exc:
                results[name] = PubChemResult(name=name, error=str(exc))

    return {n: r.__dict__ for n, r in results.items()}
