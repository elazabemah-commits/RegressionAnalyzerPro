# Regression Analyzer Pro

**Citation:** Elazab A (2026). *Regression Analyzer Pro*. GitHub repository. https://github.com/elazabemah-commits/RegressionAnalyzerPro

Standalone scientific desktop application for general-purpose regression analysis. Correlates any tabular predictor matrix **X** with a response **y**. Built with Tkinter and a robust modeling / validation pipeline (adapted from Spectral Analyzer Pro logic).

## Features

- Multiple regression models (OLS, PLSR, PCR, Ridge, Lasso, ElasticNet, Random Forest, Gradient Boosting, SVR, and more)
- Nested cross-validation, group-disjoint validation, held-out prediction
- Statistical diagnostics, residual analysis, SHAP support (optional)
- Excel export, plots, model saving/loading (RAP_MODEL_7 format)
- Reproducible verification suites and CI workflows

## Installation

Requires **Python 3.12** (or a recent compatible 3.x release).

```bash
python -m pip install -r requirements.txt
python RegressionAnalyzerPro.py
```

SHAP is optional. Install separately if needed:

```bash
pip install "shap>=0.45,<0.55"
```

## Package contents

- `RegressionAnalyzerPro.py` — main application
- `requirements.txt` / `requirements-dev.txt`
- `tests/` — verification test suites
- `tools/` — external validation and treatment-sensitivity utilities
- `.github/workflows/verify.yml` — multi-OS CI
- Documentation and verification reports

## License & Citation

Please cite as:

> Elazab A (2026). Regression Analyzer Pro. https://github.com/elazabemah-commits/RegressionAnalyzerPro

Release tag / version corresponding to the verified package: `2026.12.24-all-audit-recommendations`.

## Verification

See `VERIFICATION_REPORT.json`, `README.txt` (full release notes), and the test suites under `tests/`.
