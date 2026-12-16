"""Pick a Groq chat model that the account can actually use.

Groq retires models regularly, and a hardcoded name then fails with
``model_not_found`` on every request, silently dropping the app back to its
regex parser and canned agent comments. Every Groq call site goes through
``resolve_groq_model`` instead:

1. An explicit env var (``GROQ_MODEL``, or a per-use override such as
   ``GROQ_SWARM_MODEL``) is used if the account lists it.
2. Otherwise the best available chat model from ``client.models.list()``.
3. If the list can't be fetched, the configured name (or the default) is used
   as-is, so behaviour matches the old code.

The resolved name is cached per preferred name for the life of the process.
"""
from __future__ import annotations

import os
from typing import Callable, Iterable, Optional

DEFAULT_GROQ_MODEL = "llama-3.3-70b-versatile"

# Ids that are not general chat-completion models.
_NON_CHAT = ("whisper", "guard", "tts", "playai", "compound", "embed", "vision-preview")

# Earlier entries win. Each is a substring of a model id. Non-reasoning models
# come first: the prompts were written for them, and reasoning models are
# slower and can return an empty or non-JSON reply.
_PREFERENCE = ("llama-3.3-70b", "70b-versatile", "llama-4", "llama", "mixtral", "gemma",
               "gpt-oss-120b", "gpt-oss", "qwen")

_cache: dict[str, str] = {}


def configured_groq_model(override_env: Optional[str] = None) -> str:
    """The model name from the environment, without contacting Groq."""
    if override_env and os.getenv(override_env):
        return os.environ[override_env]
    return os.getenv("GROQ_MODEL") or DEFAULT_GROQ_MODEL


def pick_chat_model(available: Iterable[str], preferred: str) -> Optional[str]:
    """Choose ``preferred`` if available, else the best chat model in ``available``."""
    ids = [m for m in available if m]
    if preferred in ids:
        return preferred
    chat = [m for m in ids if not any(bad in m.lower() for bad in _NON_CHAT)]
    if not chat:
        return None
    for needle in _PREFERENCE:
        matches = sorted(m for m in chat if needle in m.lower())
        if matches:
            return matches[0]
    return sorted(chat)[0]


def _list_model_ids(client) -> list[str]:
    data = client.models.list()
    items = getattr(data, "data", data)
    return [getattr(m, "id", None) or (m.get("id") if isinstance(m, dict) else None) for m in items]


def resolve_groq_model(
    client=None,
    override_env: Optional[str] = None,
    *,
    list_ids: Optional[Callable[[], Iterable[str]]] = None,
    log: Callable[[str], None] = print,
) -> str:
    """Return a Groq model id to use, falling back to the configured name."""
    preferred = configured_groq_model(override_env)
    if preferred in _cache:
        return _cache[preferred]

    lister = list_ids
    if lister is None and client is not None:
        lister = lambda: _list_model_ids(client)  # noqa: E731
    if lister is None:
        return preferred

    try:
        chosen = pick_chat_model(lister(), preferred)
    except Exception as exc:  # network/auth problems: keep old behaviour
        log(f"[groq_models] Could not list Groq models ({type(exc).__name__}); using {preferred}")
        return preferred

    if not chosen:
        return preferred
    if chosen != preferred:
        log(f"[groq_models] Groq model {preferred!r} is not available; using {chosen!r}. "
            f"Set GROQ_MODEL to choose a different one.")
    _cache[preferred] = chosen
    return chosen


def groq_client_for_listing():
    """A Groq SDK client if the SDK and key are present, else None."""
    api_key = os.getenv("GROQ_API_KEY", "")
    if not api_key:
        return None
    try:
        from groq import Groq
    except Exception:
        return None
    return Groq(api_key=api_key)


# Reasoning models (gpt-oss, qwen3, deepseek-r1 ...) spend output tokens on
# hidden reasoning before the answer. With a small max_tokens the visible reply
# comes back empty or cut off, so these models get a larger budget, low
# reasoning effort, and hidden reasoning text.
_REASONING_MARKERS = ("gpt-oss", "qwen3", "qwq", "deepseek-r1", "-r1")
_REASONING_MIN_TOKENS = 2048


def is_reasoning_model(model: str) -> bool:
    m = (model or "").lower()
    return any(marker in m for marker in _REASONING_MARKERS)


def groq_chat_kwargs(model: str, max_tokens: int, *, json_object: bool = False) -> dict:
    """Extra keyword arguments for ``chat.completions.create`` on this model."""
    kwargs: dict = {"max_tokens": max_tokens}
    if is_reasoning_model(model):
        kwargs["max_tokens"] = max(max_tokens, _REASONING_MIN_TOKENS)
        if "gpt-oss" in model.lower():
            kwargs["reasoning_effort"] = "low"
            kwargs["include_reasoning"] = False
        else:
            kwargs["reasoning_format"] = "hidden"
    if json_object:
        kwargs["response_format"] = {"type": "json_object"}
    return kwargs


def groq_chat(client, model: str, messages: list, *, max_tokens: int, temperature: float,
              json_object: bool = False, log: Callable[[str], None] = print) -> str:
    """Run a chat completion and return the reply text.

    If Groq rejects one of the model-specific options (400 on an unknown or
    unsupported parameter), retry once with only ``max_tokens``.
    """
    extra = groq_chat_kwargs(model, max_tokens, json_object=json_object)
    try:
        response = client.chat.completions.create(
            model=model, messages=messages, temperature=temperature, **extra)
    except Exception as exc:
        plain = {"max_tokens": extra["max_tokens"]}
        if extra == plain:
            raise
        log(f"[groq_models] Retrying {model} without {sorted(set(extra) - set(plain))}: "
            f"{type(exc).__name__}: {exc}")
        response = client.chat.completions.create(
            model=model, messages=messages, temperature=temperature, **plain)

    content = _reply_text(response)
    if not content.strip() and is_reasoning_model(model):
        log(f"[groq_models] {model} returned an empty reply ({_reply_diagnostics(response)}); "
            f"retrying with max_tokens={_REASONING_RETRY_TOKENS}")
        response = client.chat.completions.create(
            model=model, messages=messages, temperature=temperature,
            max_tokens=_REASONING_RETRY_TOKENS)
        content = _reply_text(response)
        if not content.strip():
            log(f"[groq_models] {model} returned an empty reply again ({_reply_diagnostics(response)})")
    return content


_REASONING_RETRY_TOKENS = 4096


def _reply_text(response) -> str:
    try:
        return response.choices[0].message.content or ""
    except Exception:
        return ""


def _reply_diagnostics(response) -> str:
    """finish_reason and reasoning length, for logs. Never includes the prompt."""
    try:
        choice = response.choices[0]
        reasoning = getattr(choice.message, "reasoning", None) or ""
        return f"finish_reason={getattr(choice, 'finish_reason', None)}, reasoning_chars={len(reasoning)}"
    except Exception:
        return "no choices"
