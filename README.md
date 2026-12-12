# IntelliForm: AI-Powered Chemical Formulation & Process Optimization

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Streamlit App](https://static.streamlit.io/badges/streamlit_badge_black_white.svg)](https://intelliform.streamlit.app/)
[![tests](https://github.com/Cheme-Nova/IntelliForm/actions/workflows/tests.yml/badge.svg)](https://github.com/Cheme-Nova/IntelliForm/actions/workflows/tests.yml)
[![Paper DOI](https://img.shields.io/badge/Digital%20Discovery-10.1039%2FD6DD00112B-blue)](https://doi.org/10.1039/D6DD00112B)
[![Zenodo DOI](https://img.shields.io/badge/Zenodo-10.5281%2Fzenodo.20724435-blue)](https://doi.org/10.5281/zenodo.20724435)
[![Open in GitHub Codespaces](https://github.com/codespaces/badge.svg)](https://codespaces.new/Cheme-Nova/IntelliForm)

**IntelliForm** is an open-source agentic AI framework designed to accelerate specialty chemical R&D. It translates natural language requirements into high-precision, RDKit-validated chemical formulations and manufacturing protocols.

The methodology is peer-reviewed: *From Benchmark to Production: A Surrogate-Assisted Multi-Objective Optimization Framework for Industrial Chemical Formulation at Scale*, **Digital Discovery** (RSC, 2026), [doi:10.1039/D6DD00112B](https://doi.org/10.1039/D6DD00112B).

---

## 🌐 Ecosystem & Live Links

* **[Full Platform (Streamlit Lab)](https://intelliform.streamlit.app/):** The core R&D cockpit for internal research, lab-scale prototyping, and deep optimization.
* **[IntelliForm Free (Web)](https://chemenova.com/intelliform/free):** Public production app featuring Google Sign-in and rate-limited QSAR generation.
* **[Interactive Demo](https://chemenova.com/intelliform/demo):** A guided showcase of agentic reasoning in chemical manufacturing.
* **[Official Project Site](https://chemenova.com/intelliform/):** Documentation and ecosystem overview by ChemeNova.

---

## 🚀 Key Capabilities

* **Natural Language → Chemistry:** Convert briefs into structured SMILES and formulation tables using LLM-based parsing.
* **Multi-Objective Optimization:** Balance assay purity (e.g., target 98–99% $CaCl_2·2H_2O$), cost, and sustainability metrics.
* **Regulatory Intelligence:** Integrated QSAR modeling and regulatory screening (v0.9+).
* **Agentic Reliability:** Local JSON normalization and contradiction filtering to ensure "pilot-ready" outputs.
* **Manufacturing Digital Twin (v1.6):** Simulate the process timeline, energy/CO2, yield, and scale-up risks for a formulation from lab → bench → pilot → production batch sizes.
* **Finished-Product Templates:** Build complete products (O/W cream, laundry liquid, EC, latex paint, tablet, beverage and more; 21 templates across 7 verticals) inside phase ranges, with completeness scoring and a composition-aware manufacturing simulation. See [docs/product-templates.md](docs/product-templates.md).
* **Self-Driving Lab (SDL) Integration (v1.6):** Generate liquid-handling protocols (Opentrons OT-2 / generic) for automated lab hardware, then ingest measured results to auto-detect spec failures and propose the next blend via Closed-Loop Reformulation Intelligence™.

---

## 🛠 Architecture: "Lab vs. Product"

This repository supports a dual-stack architecture to separate research from public access:

| Feature | **Streamlit Lab** (`app.py`) | **Public Web/API** (`web/` + `api/`) |
| :--- | :--- | :--- |
| **Primary Use** | Internal R&D / Heavy Computation | Public Showcase / User Onboarding |
| **Tech Stack** | Python + Streamlit + RDKit | React (Vite) + FastAPI + Supabase |
| **UX Focus** | Complexity & Scientific Tooling | Performance, Auth, & Responsiveness |
| **Auth** | Local/Session | Google Sign-In |

---

## 📖 Quick Start

### 1. Streamlit Lab (The Chemistry Workbench)
```bash
conda create -n intelliform python=3.11 -y
conda activate intelliform
conda install -c conda-forge rdkit -y
pip install -r requirements.txt
streamlit run app.py
```

### 2. API (The Backend)
```bash
pip install -r requirements.txt
uvicorn api.main:app --reload
```

### 3. Web (The Frontend)
```bash
cd web
npm install
npm run dev
```

### Tests
```bash
pip install -r requirements-dev.txt
python -m pytest -q
```

## 📄 Citation
If IntelliForm supports your work, please cite:

```bibtex
@article{makani2026intelliform,
  author  = {Makani, Shehan S.},
  title   = {From Benchmark to Production: A Surrogate-Assisted Multi-Objective Optimization Framework for Industrial Chemical Formulation at Scale},
  journal = {Digital Discovery},
  publisher = {Royal Society of Chemistry},
  year    = {2026},
  doi     = {10.1039/D6DD00112B}
}
```

## ⚖️ License
MIT — Distributed by ChemeNova in collaboration with ChemRich Global. Built for chemists, ML engineers, and sustainability builders. 🚀
