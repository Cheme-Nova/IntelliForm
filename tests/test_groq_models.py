import pytest

import modules.groq_models as gm


@pytest.fixture(autouse=True)
def _clean(monkeypatch):
    gm._cache.clear()
    for var in ("GROQ_MODEL", "GROQ_SWARM_MODEL"):
        monkeypatch.delenv(var, raising=False)
    yield
    gm._cache.clear()


AVAILABLE = ["whisper-large-v3", "meta-llama/llama-guard-4-12b", "openai/gpt-oss-120b",
             "llama-3.1-8b-instant", "groq/compound"]


def test_retired_default_falls_back_to_an_available_chat_model():
    logs = []
    model = gm.resolve_groq_model(list_ids=lambda: AVAILABLE, log=logs.append)
    assert model == "openai/gpt-oss-120b"
    assert "not available" in logs[0]


def test_configured_model_is_kept_when_available(monkeypatch):
    monkeypatch.setenv("GROQ_MODEL", "llama-3.1-8b-instant")
    assert gm.resolve_groq_model(list_ids=lambda: AVAILABLE, log=lambda m: None) == "llama-3.1-8b-instant"


def test_swarm_override_wins_over_groq_model(monkeypatch):
    monkeypatch.setenv("GROQ_MODEL", "llama-3.1-8b-instant")
    monkeypatch.setenv("GROQ_SWARM_MODEL", "openai/gpt-oss-120b")
    assert gm.resolve_groq_model(override_env="GROQ_SWARM_MODEL", list_ids=lambda: AVAILABLE,
                                 log=lambda m: None) == "openai/gpt-oss-120b"


def test_listing_failure_keeps_configured_name(monkeypatch):
    monkeypatch.setenv("GROQ_MODEL", "some-model")

    def boom():
        raise ConnectionError("offline")

    assert gm.resolve_groq_model(list_ids=boom, log=lambda m: None) == "some-model"


def test_never_picks_non_chat_models():
    assert gm.pick_chat_model(["whisper-large-v3", "playai-tts", "llama-guard-4"], "x") is None


def test_result_is_cached():
    calls = []

    def lister():
        calls.append(1)
        return AVAILABLE

    gm.resolve_groq_model(list_ids=lister, log=lambda m: None)
    gm.resolve_groq_model(list_ids=lister, log=lambda m: None)
    assert len(calls) == 1


def test_parser_uses_resolved_model(monkeypatch):
    """The Groq parser asks the helper rather than hardcoding a model name."""
    import sys
    import types

    import modules.llm_parser as parser_module

    seen = {}

    class FakeCompletions:
        def create(self, model, **kwargs):
            seen["model"] = model
            msg = types.SimpleNamespace(content='{"max_cost": 5}')
            return types.SimpleNamespace(choices=[types.SimpleNamespace(message=msg)])

    class FakeGroq:
        def __init__(self, api_key):
            self.chat = types.SimpleNamespace(completions=FakeCompletions())
            self.models = types.SimpleNamespace(
                list=lambda: types.SimpleNamespace(data=[types.SimpleNamespace(id=i) for i in AVAILABLE]))

    monkeypatch.setitem(sys.modules, "groq", types.SimpleNamespace(Groq=FakeGroq))
    monkeypatch.setenv("GROQ_API_KEY", "test-key")
    result = parser_module._parse_with_groq("cleaner under $5/kg")
    assert seen["model"] == "openai/gpt-oss-120b"
    assert result is None or "gpt-oss-120b" in result.parser_backend
