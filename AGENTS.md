# AGENTS.md

Guidance for AI coding agents working in this repository.

## Layout
- `app.py`: Streamlit Lab (R&D workbench)
- `api/`: FastAPI backend (`api.main:app`)
- `modules/`: optimizer, QSAR, digital twin, SDL integration, regulatory and LCA modules
- `web/`: React (Vite) public frontend
- `tests/`: pytest suite

## Setup and tests
```bash
pip install -r requirements-dev.txt   # lean set; requirements.txt adds heavy optional stacks
python -m pytest -q
```
All tests must pass before a change is proposed. CI runs the same command.

## Rules
- Optional dependencies (chemprop, botorch, graphiti, brightway2, LLM SDKs) must stay optional: guard imports and keep the fallback path working.
- Keep `pulp` below 4.x until `modules/optimizer.py` is migrated to the PuLP 4 API.
- numpy, scipy, pandas and pymoo are pinned in `constraints.txt` so optimizer results don't change with library releases (they can still differ between macOS ARM and Linux x86); upgrade them together there, never by loosening a requirements file.
- Never commit secrets. Configuration goes through environment variables; see `.env.example`.
- Proprietary enterprise code lives outside this repo. Do not add or reconstruct it here.
- Render deploys are manual. Do not add auto-deploy hooks.
