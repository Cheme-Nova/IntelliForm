"""
modules/persistence.py
Supabase persistence layer for IntelliForm v0.9.

Provides project storage, retrieval, and active learning feedback
across sessions. Falls back gracefully to in-memory storage when
Supabase credentials are not configured.

Supabase schema (run migrations/001_create_tables.sql to set up):

  Table: intelliform_projects
    id              uuid  PRIMARY KEY DEFAULT uuid_generate_v4()
    session_id      text  NOT NULL
    user_email      text
    created_at      timestamptz DEFAULT now()
    application     text
    blend           jsonb
    cost_per_kg     float
    bio_pct         float
    perf_score      float
    eco_score       float
    eco_grade       text
    optimizer       text
    parser          text
    relaxed         boolean
    nl_input        text
    parent_id       uuid  REFERENCES intelliform_projects(id)

  Table: intelliform_feedback
    id              uuid  PRIMARY KEY DEFAULT uuid_generate_v4()
    session_id      text
    smiles          text
    target          text   -- 'Biodegradability' | 'Ecotoxicity' | 'Performance'
    predicted       float
    actual          float
    created_at      timestamptz DEFAULT now()

  Table: intelliform_pilot_bookings
    id              uuid  PRIMARY KEY DEFAULT uuid_generate_v4()
    session_id      text
    user_email      text
    blend           jsonb
    cost_per_kg     float
    batch_kg        int
    quote_usd       float
    application     text
    created_at      timestamptz DEFAULT now()
    status          text DEFAULT 'pending'
"""
import os
import json
import uuid
from datetime import datetime
from typing import Dict, List, Optional, Any

# ── Optional Supabase import ──────────────────────────────────────────────────
try:
    from supabase import create_client, Client
    SUPABASE_OK = True
except ImportError:
    SUPABASE_OK = False

# ── In-memory fallback store ──────────────────────────────────────────────────
_MEMORY_STORE: Dict[str, List] = {
    "projects": [],
    "feedback": [],
    "bookings": [],
    "usage": [],
}


# ── Client singleton ──────────────────────────────────────────────────────────

def _get_client() -> Optional[Any]:
    if not SUPABASE_OK:
        return None
    url  = os.getenv("SUPABASE_URL", "")
    # Server-side: prefer the service-role key so these tables can keep RLS on.
    key  = os.getenv("SUPABASE_SERVICE_ROLE_KEY", "") or os.getenv("SUPABASE_ANON_KEY", "")
    if not url or not key:
        return None
    try:
        return create_client(url, key)
    except Exception:
        return None


def is_connected() -> bool:
    """Returns True if Supabase is configured and reachable."""
    return _get_client() is not None


# ── Project storage ───────────────────────────────────────────────────────────

def save_project(
    project: Dict,
    session_id: str,
    user_email: str = "",
    parent_id: Optional[str] = None,
) -> Optional[str]:
    """
    Persist a formulation project.
    Returns the project UUID on success, None on error (never raises).
    """
    project_id = str(uuid.uuid4())
    record = {
        "id":          project_id,
        "session_id":  session_id,
        "user_email":  user_email,
        "created_at":  datetime.utcnow().isoformat(),
        "application": project.get("application"),
        "blend":       project.get("blend", {}),
        "cost_per_kg": project.get("cost"),
        "bio_pct":     project.get("bio"),
        "perf_score":  project.get("perf"),
        "eco_score":   project.get("eco_score"),
        "eco_grade":   project.get("eco_grade"),
        "optimizer":   project.get("optimizer", "pulp"),
        "parser":      project.get("parser", "regex"),
        "relaxed":     project.get("relaxed", False),
        "nl_input":    project.get("input", ""),
        "parent_id":   parent_id,
    }

    client = _get_client()
    if client:
        try:
            client.table("intelliform_projects").insert(record).execute()
            return project_id
        except Exception as e:
            print(f"[persistence] Supabase save failed: {e}")

    # Fallback to memory
    _MEMORY_STORE["projects"].append(record)
    return project_id


def load_projects_for_user(user_email: str, limit: int = 50) -> List[Dict]:
    client = _get_client()
    if client:
        try:
            resp = (
                client.table("intelliform_projects")
                .select("*")
                .eq("user_email", user_email)
                .order("created_at", desc=True)
                .limit(limit)
                .execute()
            )
            return resp.data or []
        except Exception as e:
            print(f"[persistence] Supabase user load failed: {e}")

    return [p for p in reversed(_MEMORY_STORE["projects"])
            if p.get("user_email") == user_email][:limit]


def record_usage(user_id: str, user_email: str = "", action: str = "formulate") -> bool:
    record = {
        "user_id": user_id,
        "user_email": user_email,
        "action": action,
        "created_at": datetime.utcnow().isoformat(),
    }
    client = _get_client()
    if client:
        try:
            client.table("intelliform_user_usage").insert(record).execute()
            return True
        except Exception as e:
            print(f"[persistence] Usage save failed: {e}")

    _MEMORY_STORE["usage"].append(record)
    return False


def load_recent_usage_count(user_id: str, hours: int = 24, action: str = "formulate") -> int:
    cutoff = datetime.utcnow().timestamp() - (hours * 3600)
    client = _get_client()
    if client:
        try:
            iso_cutoff = datetime.utcfromtimestamp(cutoff).isoformat()
            resp = (
                client.table("intelliform_user_usage")
                .select("user_id", count="exact")
                .eq("user_id", user_id)
                .eq("action", action)
                .gte("created_at", iso_cutoff)
                .execute()
            )
            return resp.count or 0
        except Exception as e:
            print(f"[persistence] Usage count failed: {e}")

    return len([
        item for item in _MEMORY_STORE["usage"]
        if item.get("user_id") == user_id
        and item.get("action") == action
        and datetime.fromisoformat(item.get("created_at")).timestamp() >= cutoff
    ])


def load_projects(session_id: str, limit: int = 50) -> List[Dict]:
    """
    Load projects for a session (most recent first).
    """
    client = _get_client()
    if client:
        try:
            resp = (
                client.table("intelliform_projects")
                .select("*")
                .eq("session_id", session_id)
                .order("created_at", desc=True)
                .limit(limit)
                .execute()
            )
            return resp.data or []
        except Exception as e:
            print(f"[persistence] Supabase load failed: {e}")

    # Memory fallback
    return [p for p in reversed(_MEMORY_STORE["projects"])
            if p.get("session_id") == session_id][:limit]


def load_all_projects(limit: int = 200) -> List[Dict]:
    """Load all projects across sessions (admin view)."""
    client = _get_client()
    if client:
        try:
            resp = (
                client.table("intelliform_projects")
                .select("*")
                .order("created_at", desc=True)
                .limit(limit)
                .execute()
            )
            return resp.data or []
        except Exception as e:
            print(f"[persistence] Supabase load_all failed: {e}")

    return list(reversed(_MEMORY_STORE["projects"]))[:limit]


def load_project_lineage(project_id: str) -> List[Dict]:
    """
    Return the ancestry chain for a project, from root to the given project_id.
    Each element is a project record dict. Empty list if not found.
    """
    def _find(pid: str, store: List[Dict]) -> Optional[Dict]:
        return next((p for p in store if p.get("id") == pid), None)

    client = _get_client()
    if client:
        try:
            chain = []
            current_id: Optional[str] = project_id
            seen = set()
            while current_id and current_id not in seen:
                seen.add(current_id)
                resp = (
                    client.table("intelliform_projects")
                    .select("*")
                    .eq("id", current_id)
                    .limit(1)
                    .execute()
                )
                row = (resp.data or [None])[0]
                if not row:
                    break
                chain.append(row)
                current_id = row.get("parent_id")
            chain.reverse()
            return chain
        except Exception as e:
            print(f"[persistence] load_project_lineage failed: {e}")

    # Memory fallback
    store = _MEMORY_STORE["projects"]
    chain = []
    current_id: Optional[str] = project_id
    seen: set = set()
    while current_id and current_id not in seen:
        seen.add(current_id)
        row = _find(current_id, store)
        if not row:
            break
        chain.append(row)
        current_id = row.get("parent_id")
    chain.reverse()
    return chain


# ── Active learning feedback ──────────────────────────────────────────────────

def save_feedback(session_id: str, smiles: str, target: str,
                  predicted: float, actual: float) -> bool:
    """Store a validated data point for QSAR active learning."""
    record = {
        "session_id": session_id,
        "smiles":     smiles,
        "target":     target,
        "predicted":  predicted,
        "actual":     actual,
        "created_at": datetime.utcnow().isoformat(),
    }
    client = _get_client()
    if client:
        try:
            client.table("intelliform_feedback").insert(record).execute()
            return True
        except Exception as e:
            print(f"[persistence] Feedback save failed: {e}")

    _MEMORY_STORE["feedback"].append(record)
    return False


def load_feedback_for_retraining() -> List[Dict]:
    """Load all validated feedback for model retraining."""
    client = _get_client()
    if client:
        try:
            resp = client.table("intelliform_feedback").select("*").execute()
            return resp.data or []
        except Exception:
            pass
    return _MEMORY_STORE["feedback"]


# ── Pilot bookings ────────────────────────────────────────────────────────────

def save_booking(session_id: str, blend: Dict, cost_per_kg: float,
                 batch_kg: int, quote_usd: float, application: str,
                 user_email: str = "") -> bool:
    """Record a pilot booking request."""
    record = {
        "session_id":  session_id,
        "user_email":  user_email,
        "blend":       blend,
        "cost_per_kg": cost_per_kg,
        "batch_kg":    batch_kg,
        "quote_usd":   quote_usd,
        "application": application,
        "created_at":  datetime.utcnow().isoformat(),
        "status":      "pending",
    }
    client = _get_client()
    if client:
        try:
            client.table("intelliform_pilot_bookings").insert(record).execute()
            return True
        except Exception as e:
            print(f"[persistence] Booking save failed: {e}")

    _MEMORY_STORE["bookings"].append(record)
    return False


# ── SQL migration helper ──────────────────────────────────────────────────────

MIGRATION_SQL = """
-- Run this in your Supabase SQL editor to set up IntelliForm tables
-- migrations/001_create_tables.sql

CREATE EXTENSION IF NOT EXISTS "uuid-ossp";

CREATE TABLE IF NOT EXISTS intelliform_projects (
    id          UUID PRIMARY KEY DEFAULT uuid_generate_v4(),
    session_id  TEXT NOT NULL,
    user_email  TEXT,
    created_at  TIMESTAMPTZ DEFAULT NOW(),
    application TEXT,
    blend       JSONB,
    cost_per_kg FLOAT,
    bio_pct     FLOAT,
    perf_score  FLOAT,
    eco_score   FLOAT,
    eco_grade   TEXT,
    optimizer   TEXT,
    parser      TEXT,
    relaxed     BOOLEAN,
    nl_input    TEXT,
    parent_id   UUID REFERENCES intelliform_projects(id)
);

-- Add parent_id to existing tables (idempotent)
ALTER TABLE intelliform_projects
    ADD COLUMN IF NOT EXISTS parent_id UUID REFERENCES intelliform_projects(id);

CREATE TABLE IF NOT EXISTS intelliform_feedback (
    id          UUID PRIMARY KEY DEFAULT uuid_generate_v4(),
    session_id  TEXT,
    smiles      TEXT,
    target      TEXT,
    predicted   FLOAT,
    actual      FLOAT,
    created_at  TIMESTAMPTZ DEFAULT NOW()
);

CREATE TABLE IF NOT EXISTS intelliform_pilot_bookings (
    id          UUID PRIMARY KEY DEFAULT uuid_generate_v4(),
    session_id  TEXT,
    user_email  TEXT,
    blend       JSONB,
    cost_per_kg FLOAT,
    batch_kg    INT,
    quote_usd   FLOAT,
    application TEXT,
    created_at  TIMESTAMPTZ DEFAULT NOW(),
    status      TEXT DEFAULT 'pending'
);

CREATE TABLE IF NOT EXISTS intelliform_user_usage (
    id          UUID PRIMARY KEY DEFAULT uuid_generate_v4(),
    user_id     TEXT NOT NULL,
    user_email  TEXT,
    action      TEXT NOT NULL DEFAULT 'formulate',
    created_at  TIMESTAMPTZ DEFAULT NOW()
);

-- Index for fast session lookups
CREATE INDEX IF NOT EXISTS idx_projects_session  ON intelliform_projects(session_id);
CREATE INDEX IF NOT EXISTS idx_feedback_session  ON intelliform_feedback(session_id);
CREATE INDEX IF NOT EXISTS idx_bookings_session  ON intelliform_pilot_bookings(session_id);
CREATE INDEX IF NOT EXISTS idx_usage_user       ON intelliform_user_usage(user_id);
"""
