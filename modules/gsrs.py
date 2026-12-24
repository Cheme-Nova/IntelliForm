"""
modules/gsrs.py
FDA Global Substance Registration System (GSRS) lookup for IntelliForm.

PubChem has compound records for single structures. Polymers, gums,
ethoxylates and natural mixtures (UVCBs) mostly have none, or only one
representative constituent (lecithin). GSRS defines substances per ISO 11238,
including "structurally diverse", polymer and mixture classes, so it is the
identity source for those. Free public REST API, no key:
https://gsrs.ncats.nih.gov/api/v1

A hit is accepted only when one of the record's names equals the query
(ignoring bracketed tags such as "[USAN]"): GSRS's name search matches
phrases, so "xanthan gum" also returns "gadolinium xanthan gum complex".
Results, including misses, are cached in-process; network errors are not.
"""
from __future__ import annotations

import logging
import re
import time
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple
from urllib.parse import quote

logger = logging.getLogger(__name__)

GSRS_API = "https://gsrs.ncats.nih.gov/api/v1"
_TIMEOUT_S = 10
_MAX_HITS = 5
_CACHE: Dict[str, Tuple[float, Optional["GSRSRecord"]]] = {}
_CACHE_TTL = 7 * 24 * 3600
_HEADERS = {"User-Agent": "IntelliForm substance lookup", "Accept": "application/json"}


@dataclass
class GSRSRecord:
    name: str                       # GSRS display name
    unii: Optional[str]             # FDA UNII (approvalID)
    substance_class: str            # chemical | structurallyDiverse | polymer | mixture | protein ...
    cas: Optional[str] = None
    ec: Optional[str] = None
    uuid: Optional[str] = None


def _get(url: str):
    import requests
    r = requests.get(url, headers=_HEADERS, timeout=_TIMEOUT_S)
    r.raise_for_status()
    return r.json()


def _clean(name: str) -> str:
    return re.sub(r"\s*\[[^\]]*\]", "", str(name)).strip().lower()


def _codes(uuid: str) -> Tuple[Optional[str], Optional[str]]:
    codes = _get(f"{GSRS_API}/substances({uuid})/codes")
    def pick(system: str) -> Optional[str]:
        rows = [c for c in codes if c.get("codeSystem") == system]
        rows.sort(key=lambda c: c.get("type") != "PRIMARY")
        return rows[0].get("code") if rows else None
    return pick("CAS"), pick("ECHA (EC/EINECS)")


def lookup(name: str) -> Optional[GSRSRecord]:
    """GSRS record whose name equals `name`, or None. Raises on network errors."""
    key = _clean(name)
    now = time.time()
    if key in _CACHE and now - _CACHE[key][0] < _CACHE_TTL:
        return _CACHE[key][1]

    query = quote(f'root_names_name:"{key.upper()}"')
    hits: List[dict] = _get(f"{GSRS_API}/substances/search?q={query}&top={_MAX_HITS}").get("content", [])
    record = None
    for hit in hits[:_MAX_HITS]:
        names = [hit.get("_name", "")]
        if _clean(names[0]) != key:
            names_url = (hit.get("_names") or {}).get("url")
            names = [n.get("name", "") for n in _get(names_url)] if names_url else []
        if any(_clean(n) == key for n in names):
            cas, ec = _codes(hit["uuid"]) if hit.get("uuid") else (None, None)
            record = GSRSRecord(name=hit.get("_name", name), unii=hit.get("approvalID"),
                                substance_class=hit.get("substanceClass", ""), cas=cas, ec=ec,
                                uuid=hit.get("uuid"))
            break
    _CACHE[key] = (now, record)
    return record
