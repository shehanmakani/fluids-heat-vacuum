# AGENTS.md

Guidance for AI coding agents working in this repository.

## Layout
- `thermalform/`: immersion-cooling fluid models, data, results and tests
- `space/lubricants/`: vacuum operating-window model for space lubricant base oils
- `space/outgassing/`: NASA outgassing data, statistical model, ASTM E595 simulator
- `platforms/`: IntelliForm ThermalForm vertical and OrbitChem E595 module
- `reports/`: technical reports; `docs/`: GitHub Pages site

## Reproduce
```bash
pip install -r requirements.txt
cd thermalform && python -m pytest -q && python evaluate_leads.py
cd ../space/lubricants && python spacelub.py
cd ../outgassing && python profile.py && python model.py && python e595sim.py
```
CI runs exactly these steps. `model.py` reads the `og_clean.pkl` that `profile.py` writes.

## Rules
- Any change to a model must keep the published headline numbers in `README.md` and `reports/` reproducible, or update them in the same change.
- New research runs belong on ChemeNova's platforms (IntelliForm, OrbitChem) via `platforms/`, not as stand-alone scripts.
- Do not commit generated `.pkl` files or caches.
