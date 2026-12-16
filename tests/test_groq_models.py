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
    assert model == "llama-3.1-8b-instant"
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
            seen["kwargs"] = kwargs
            msg = types.SimpleNamespace(content='{"max_cost": 5}')
            return types.SimpleNamespace(choices=[types.SimpleNamespace(message=msg)])

    class FakeGroq:
        def __init__(self, api_key):
            self.chat = types.SimpleNamespace(completions=FakeCompletions())
            self.models = types.SimpleNamespace(
                list=lambda: types.SimpleNamespace(data=[types.SimpleNamespace(id=i) for i in AVAILABLE]))

    monkeypatch.setitem(sys.modules, "groq", types.SimpleNamespace(Groq=FakeGroq))
    monkeypatch.setenv("GROQ_API_KEY", "test-key")
    monkeypatch.setenv("GROQ_MODEL", "openai/gpt-oss-120b")
    result = parser_module._parse_with_groq("cleaner under $5/kg")
    assert seen["model"] == "openai/gpt-oss-120b"
    assert seen["kwargs"]["max_tokens"] >= 2048
    assert result is None or "gpt-oss-120b" in result.parser_backend


def test_reasoning_models_get_budget_and_low_effort():
    kw = gm.groq_chat_kwargs("openai/gpt-oss-120b", 300)
    assert kw["max_tokens"] >= 2048
    assert kw["reasoning_effort"] == "low" and kw["include_reasoning"] is False
    assert gm.groq_chat_kwargs("qwen/qwen3-32b", 300)["reasoning_format"] == "hidden"
    assert gm.groq_chat_kwargs("llama-3.1-8b-instant", 300) == {"max_tokens": 300}


def test_groq_chat_retries_without_unsupported_params():
    import types

    calls = []

    class Completions:
        def create(self, **kwargs):
            calls.append(kwargs)
            if "reasoning_effort" in kwargs:
                raise ValueError("400: unsupported parameter reasoning_effort")
            msg = types.SimpleNamespace(content='{"ok": 1}')
            return types.SimpleNamespace(choices=[types.SimpleNamespace(message=msg)])

    client = types.SimpleNamespace(chat=types.SimpleNamespace(completions=Completions()))
    out = gm.groq_chat(client, "openai/gpt-oss-120b", [{"role": "user", "content": "x"}],
                       max_tokens=300, temperature=0.1, log=lambda m: None)
    assert out == '{"ok": 1}'
    assert len(calls) == 2
    assert calls[1]["max_tokens"] >= 2048 and "reasoning_effort" not in calls[1]


def test_groq_chat_does_not_retry_plain_models():
    import types

    class Completions:
        def create(self, **kwargs):
            raise ValueError("boom")

    client = types.SimpleNamespace(chat=types.SimpleNamespace(completions=Completions()))
    with pytest.raises(ValueError):
        gm.groq_chat(client, "llama-3.1-8b-instant", [], max_tokens=10, temperature=0, log=lambda m: None)


def test_reasoning_model_only_used_when_no_plain_chat_model():
    assert gm.pick_chat_model(["openai/gpt-oss-120b", "qwen/qwen3-32b"], "gone") == "openai/gpt-oss-120b"
    assert gm.pick_chat_model(["openai/gpt-oss-120b", "llama-3.1-8b-instant"], "gone") == "llama-3.1-8b-instant"


def _reply(content, finish="stop"):
    import types
    msg = types.SimpleNamespace(content=content, reasoning="x" * 50)
    return types.SimpleNamespace(choices=[types.SimpleNamespace(message=msg, finish_reason=finish)])


def test_empty_reasoning_reply_is_retried_with_bigger_budget():
    import types

    calls, logs = [], []

    class Completions:
        def create(self, **kwargs):
            calls.append(kwargs)
            return _reply("" if len(calls) == 1 else '{"max_cost": 4}', "length")

    client = types.SimpleNamespace(chat=types.SimpleNamespace(completions=Completions()))
    out = gm.groq_chat(client, "openai/gpt-oss-120b", [], max_tokens=300, temperature=0.1, log=logs.append)
    assert out == '{"max_cost": 4}'
    assert calls[1]["max_tokens"] == 4096
    assert "finish_reason=length" in logs[0] and "reasoning_chars=50" in logs[0]


def test_parser_logs_non_json_reply(monkeypatch):
    import sys
    import types

    import modules.llm_parser as parser_module

    class FakeGroq:
        def __init__(self, api_key):
            self.chat = types.SimpleNamespace(completions=types.SimpleNamespace(
                create=lambda **kw: _reply("Sure! Here are the constraints you asked for.")))
            self.models = types.SimpleNamespace(list=lambda: types.SimpleNamespace(
                data=[types.SimpleNamespace(id="llama-3.1-8b-instant")]))

    logs = []
    monkeypatch.setitem(sys.modules, "groq", types.SimpleNamespace(Groq=FakeGroq))
    monkeypatch.setenv("GROQ_API_KEY", "test-key")
    monkeypatch.setattr(parser_module, "_log_error", logs.append)
    assert parser_module._parse_with_groq("cleaner under $5/kg") is None
    assert any("had no usable JSON" in m and "Sure! Here are" in m for m in logs)
