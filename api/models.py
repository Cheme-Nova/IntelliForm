from pydantic import BaseModel, Field, model_validator
from typing import Literal, Optional, List, Dict, Any

LIMIT_FIELDS = ("max_cost", "min_bio", "min_perf")


class _LimitsRequest(BaseModel):
    """Optimizer request whose limits may be sent inside ``constraints`` or at
    the top level. Top-level limits used to be dropped silently, so the
    vertical's defaults applied instead; now they are folded into
    ``constraints``, and conflicting values in both places are rejected."""

    @model_validator(mode="before")
    @classmethod
    def _fold_top_level_limits(cls, data):
        if not isinstance(data, dict):
            return data
        top = {k: data[k] for k in LIMIT_FIELDS if k in data and data[k] is not None}
        if not top:
            return data
        data = {k: v for k, v in data.items() if k not in LIMIT_FIELDS}
        constraints = dict(data.get("constraints") or {})
        for key, value in top.items():
            if key in constraints and constraints[key] is not None and constraints[key] != value:
                raise ValueError(
                    f"{key} given twice with different values: {value!r} at the top level "
                    f"and {constraints[key]!r} in constraints"
                )
            constraints[key] = value
        data["constraints"] = constraints
        return data

class FormulateRequest(BaseModel):
    input_text: str
    vertical: str
    batch_size: float = 1000.0
    opt_mode: str = "auto"
    constraints: Optional[Dict[str, Any]] = {}

class ParetoRequest(_LimitsRequest):
    vertical: str
    constraints: Optional[Dict[str, Any]] = {}
    n_solutions: int = 10
    # Design a functional system (e.g. "emulsifier", "surfactant", "thickener"):
    # restricts the pool to ingredients with that function.
    target_function: Optional[str] = None
    exclude_ingredients: Optional[List[str]] = None
    # Drop every ingredient flagged Ethoxylated in the database (PEGs, -eth
    # names, polysorbates, ...) without listing names.
    exclude_ethoxylates: bool = False
    # Build a finished product inside a template's phases (e.g. "ow_cream");
    # see GET /api/v1/product-templates. Not combinable with target_function.
    product_template: Optional[str] = None
    max_single_ingredient_pct: Optional[float] = None
    # Without target_function or product_template, build the vertical's default
    # complete product (water, surfactants, ... in range). Set False for raw blends,
    # which are still safety-screened but are ingredient mixes, not products.
    require_complete_product: bool = True
    # "auto": exact HiGHS MILP frontier for linear problems (functional systems,
    # raw blends), NSGA-III for product templates. "exact" or "nsga3" forces one.
    solver: Literal["auto", "exact", "nsga3"] = "auto"
    # Credit synergistic surfactant pairs (regular-solution theory); exact solver only.
    surfactant_synergy: bool = False

class BayesianRequest(_LimitsRequest):
    vertical: str
    constraints: Optional[Dict[str, Any]] = {}
    n_iterations: int = 5
    state: Optional[Dict[str, Any]] = None

class MOBORequest(_LimitsRequest):
    vertical: str
    constraints: Optional[Dict[str, Any]] = {}
    n_iterations: int = 5
    state: Optional[Dict[str, Any]] = None

class QSARRequest(BaseModel):
    smiles: List[str]
    properties: Optional[List[str]] = ["biodegradability", "ecotox", "performance"]

class ReformulateRequest(BaseModel):
    blend: Dict[str, float]
    failure_type: str
    vertical: str
    constraints: Optional[Dict[str, Any]] = {}

class DigitalTwinRequest(BaseModel):
    blend: Dict[str, float]
    batch_kg: float = 500.0
    manufacturing_process: Optional[str] = None
    manufacturing_route: Optional[str] = None
    vertical: str = "all"
    grid_region: str = "US"
    compare_scales: bool = False
    # Supplies the process when manufacturing_process is omitted, and the target pH
    product_template: Optional[str] = None
    # Sets the electricity grid factor (overrides grid_region), e.g. "India", "US", "Germany"
    production_country: Optional[str] = None
    target_ph: Optional[float] = None

class SDLProtocolRequest(BaseModel):
    blend: Dict[str, float]
    batch_scale_g: float = 10.0
    platform: str = "opentrons_ot2"
    target_specs: Optional[Dict[str, float]] = {}

class SDLIngestRequest(BaseModel):
    blend: Dict[str, float]
    measured: Dict[str, float]
    target_specs: Dict[str, float]
    vertical: str = "all"
    iteration: int = 1
    batch_id: Optional[str] = None

class HealthResponse(BaseModel):
    status: str
    version: str
    # Short git commit of the running build (Render's RENDER_GIT_COMMIT); None locally.
    commit: Optional[str] = None
    modules: List[str]


# ── Active Learning / LIMS endpoints ─────────────────────────────────────────

class ALFeedbackRequest(BaseModel):
    smiles: str = Field(..., description="SMILES string of the tested compound")
    target: str = Field(..., description="'Biodegradability' | 'Ecotoxicity' | 'Performance'")
    actual_value: float = Field(..., description="Lab-measured value (Bio: 0-100%, Etox: 1-10, Perf: 0-100)")
    source_system: Optional[str] = Field(None, description="LIMS system identifier e.g. 'LabVantage', 'SAP-QM'")
    batch_id: Optional[str] = Field(None, description="Lab batch or experiment reference ID")

class ALFeedbackRecord(BaseModel):
    smiles: str
    target: str
    actual_value: float
    batch_id: Optional[str] = None

class ALFeedbackBatchRequest(BaseModel):
    records: List[ALFeedbackRecord] = Field(..., description="List of lab results to submit (max 200)")
    source_system: Optional[str] = Field(None, description="LIMS system identifier")


# ── Webhook endpoints ─────────────────────────────────────────────────────────

class WebhookRegisterRequest(BaseModel):
    url: str = Field(..., description="HTTPS endpoint that will receive POST events")
    events: Optional[List[str]] = Field(None, description="Event names to subscribe to (default: all)")
    description: Optional[str] = Field("", description="Human-readable label for this webhook")

class WebhookResponse(BaseModel):
    id: str
    url: str
    events: List[str]
    created_at: str
    active: bool
    description: str


# ── Admin API key endpoints ───────────────────────────────────────────────────

# ── Supply chain / supplier portal ───────────────────────────────────────────

class SupplierRegisterRequest(BaseModel):
    name: str = Field(..., description="Company or individual supplier name")
    email: str = Field(..., description="Primary contact email")
    country: str = Field(..., description="Country of operation (ISO alpha-2 or full name)")
    certifications: Optional[List[str]] = Field([], description="e.g. ISO9001, Ecocert, REACH")
    description: str = Field("", description="Short company bio / product focus")

class SupplierResponse(BaseModel):
    id: str
    name: str
    email: str
    country: str
    certifications: List[str]
    status: str
    api_key_prefix: str
    joined_at: str
    description: str

class SupplierListingRequest(BaseModel):
    ingredient_name: str
    price_per_kg: float = Field(..., gt=0)
    currency: str = "USD"
    moq_kg: float = Field(25.0, gt=0, description="Minimum order quantity in kg")
    lead_time_days: int = Field(14, ge=1, description="Typical lead time in days")
    availability: str = Field("in_stock", description="in_stock | limited | out_of_stock")
    certifications: Optional[List[str]] = []
    valid_until: Optional[str] = Field(None, description="ISO date until which price is valid")

class SupplierListingResponse(BaseModel):
    id: str
    supplier_id: str
    supplier_name: str
    ingredient_name: str
    price_per_kg: float
    currency: str
    moq_kg: float
    lead_time_days: int
    availability: str
    certifications: List[str]
    valid_until: Optional[str]
    created_at: str
    updated_at: str

class SupplyChainBlendRequest(BaseModel):
    blend: Dict[str, Any] = Field(..., description="ingredient → weight %")


# ── Admin API key endpoints ───────────────────────────────────────────────────

class APIKeyCreateRequest(BaseModel):
    org_name: str = Field(..., description="Organisation or customer name")
    scopes: Optional[List[str]] = Field(None, description="Subset of ALL_SCOPES; defaults to all")
    rate_limit_per_hour: int = Field(200, description="Max requests per sliding 1-hour window")
    description: str = Field("", description="Human-readable label for this key")

class APIKeyResponse(BaseModel):
    id: str
    key_prefix: str
    org_name: str
    scopes: List[str]
    rate_limit_per_hour: int
    created_at: str
    last_used_at: Optional[str]
    active: bool
    description: str
