"""AI agent commentary must not claim compliance or manufacturing readiness."""
import pytest

import modules.agents as agents
from modules.llm_parser import ParseResult
from modules.optimizer import OptResult

# Comments the live Groq swarm returned for Suellen's prompts (2026-12-16).
LIVE_OVERCLAIMS = [
    "All components are REACH‑registered and EPA‑listed; benzethonium chloride at 0.02 % complies "
    "with current food‑contact limits, so the product is ready for use.",
    "All ingredients are REACH‑registered and EPA‑TSCA compliant; the formulation is therefore ready "
    "for pilot‑scale trials without additional testing.",
]


def _result():
    return OptResult(success=True, blend={"Water": 82.3, "Methyl Soyate": 13.2, "Alkyl Glucoside": 4.5},
                     cost_per_kg=0.47, bio_pct=89.8, perf_score=87.0, status="Optimal", vertical="industrial")


def _parsed():
    parsed = ParseResult.__new__(ParseResult)
    parsed.application_type = "industrial"
    return parsed


@pytest.mark.parametrize("text", LIVE_OVERCLAIMS + [
    "The blend is ready for immediate manufacturing.",
    "This cleaner is food-contact safe.",
    "No further testing is needed.",
    "The surfactant is GRAS approved.",
])
def test_overclaims_are_detected(text):
    assert agents._is_overclaim(text)


@pytest.mark.parametrize("text", [
    "REACH registration, TSCA inventory status and food-contact clearance must be confirmed before any batch.",
    "Check that each ingredient is REACH-registered before scale-up.",
    "Sodium metasilicate is corrosive; verify compliance with OSHA labeling.",
    "At $0.47/kg the raw-material cost is low; confirm with supplier quotes.",
    "With 89.8% bio-based content, the blend leverages renewable methyl soyate.",
])
def test_hedged_or_neutral_comments_pass(text):
    assert not agents._is_overclaim(text)


def test_swarm_replaces_overclaiming_llm_comments(monkeypatch):
    llm = [
        "**💰 Cost Agent**: $0.47/kg is low for this application.",
        "**🌿 Green Agent**: 89.8% bio-based from methyl soyate and alkyl glucoside.",
        "**⚗️ Performance Agent**: 87/100 suits a heavy-duty degreaser.",
        "**📋 Regulatory Agent**: " + LIVE_OVERCLAIMS[1],
    ]
    monkeypatch.setattr(agents, "_swarm_via_groq", lambda result, parsed: list(llm))
    out = agents.run_agent_swarm(_result(), _parsed(), vertical="industrial")

    assert out[:3] == llm[:3]  # clean comments are kept
    assert "REACH‑registered" not in out[3]
    assert "not a safety or regulatory clearance" in out[3]
    assert not any(agents._is_overclaim(c) for c in out)


def test_swarm_adds_disclaimer_to_clean_regulatory_comment(monkeypatch):
    llm = ["c", "g", "p", "**📋 Regulatory Agent**: REACH status and an SDS must be confirmed."]
    monkeypatch.setattr(agents, "_swarm_via_groq", lambda result, parsed: list(llm))
    out = agents.run_agent_swarm(_result(), _parsed(), vertical="industrial")
    assert out[3].startswith(llm[3])
    assert "not a safety or regulatory clearance" in out[3]


def test_both_llm_prompts_carry_the_claims_policy():
    import inspect

    assert agents._CLAIMS_POLICY in agents._SYSTEM_PROMPT
    assert "_CLAIMS_POLICY" in inspect.getsource(agents._swarm_via_groq)
    assert "pilot readiness" not in agents._SYSTEM_PROMPT


def test_static_cost_agent_invents_no_market_benchmark():
    text = agents._swarm_fallback(_result(), _parsed())[0]
    assert "under typical" not in text and "%" not in text


# Cost comments the live Groq swarm returned after the claims policy shipped.
LIVE_PRICE_INVENTIONS = [
    "At $0.47/kg the blend is well below typical industrial surfactant blends, which often range "
    "from $0.5 to $2 /kg.",
    "The raw-material cost of $0.47/kg sits under the $0.8‑$1.5 /kg seen for comparable degreasers.",
]


@pytest.mark.parametrize("text", LIVE_PRICE_INVENTIONS + [
    "At $0.47/kg it is about 22% under typical Ecocert-certified formulations.",
    "Competitor products sell for $3.20/kg.",
    "That is 40% cheaper than a solvent degreaser.",
    "This is close to the market price of $0.45/kg.",
])
def test_invented_prices_are_detected(text):
    assert agents._invents_price(text, [0.47, 5.0])


@pytest.mark.parametrize("text", [
    "At $0.47/kg the raw-material cost leaves wide headroom under the $5/kg budget.",
    "Raw materials come to about $0.5/kg; confirm with supplier quotes.",
    "With 89.8% bio-based content, the blend leverages renewable methyl soyate.",
    "Methyl soyate is a commodity solvent with steady supply.",
])
def test_given_prices_pass(text):
    assert not agents._invents_price(text, [0.47, 5.0])


def test_swarm_replaces_cost_comment_with_invented_range(monkeypatch):
    parsed = _parsed()
    parsed.max_cost = 5.0
    llm = [
        "**💰 Cost Agent**: " + LIVE_PRICE_INVENTIONS[0],
        "**🌿 Green Agent**: 89.8% bio-based from methyl soyate and alkyl glucoside.",
        "**⚗️ Performance Agent**: 87/100 suits a heavy-duty degreaser.",
        "**📋 Regulatory Agent**: REACH status and an SDS must be confirmed.",
    ]
    monkeypatch.setattr(agents, "_swarm_via_groq", lambda result, parsed: list(llm))
    out = agents.run_agent_swarm(_result(), parsed, vertical="industrial")

    assert out[0] == agents._swarm_fallback(_result(), parsed)[0]
    assert out[1:3] == llm[1:3]


def test_prompts_ask_for_budget_headroom_not_market_comparison():
    import inspect

    assert "market benchmarks" not in agents._SYSTEM_PROMPT
    assert "vs. market" not in inspect.getsource(agents._swarm_via_groq)
    parsed = _parsed()
    parsed.max_cost = 5.0
    assert agents._budget_line(parsed) == "Budget: $5/kg max\n"
    assert agents._budget_line(_parsed()) == ""
