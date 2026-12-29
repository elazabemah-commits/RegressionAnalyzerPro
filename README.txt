REGRESSION ANALYZER PRO — FINAL VERIFIED RELEASE
================================================

Release: 2026.12.24-all-audit-recommendations
Saved-model format: RAP_MODEL_7
Deployment pipeline: closed_pipeline_gen_v5
Canonical application: RegressionAnalyzerPro.py
Application SHA-256: 88fc23e930289e70476ebf15710d95dd459399d70651689e660985ea42bb0ab4

PACKAGE CONTENTS
----------------
RegressionAnalyzerPro.py                         Standalone Tkinter application
RegressionAnalyzerPro_User_Manual_Final.pdf     Scientific user manual
requirements.txt                                Required Python dependencies
requirements-dev.txt                            Pinned static-analysis development dependencies
.github/workflows/verify.yml                    Ubuntu/Windows/macOS CI workflow
VERIFICATION_REPORT.json                        Enforced 29-suite test and QA report
minimum_dependency_verification.json            Complete suite at declared minimum versions
full_mode_verification.json                     Independent 14-model Full-mode check
shap_verification.json                          Real linear/tree/kernel SHAP PASS
tests/                                          Reproducible verification suites
tools/external_validation_analysis.py           Fixed-prediction external-analysis tool
tools/run_attached_data_validation.py           Reproducible attached-data grouped validation
tools/run_treatment_sensitivity.py               Frozen-prediction treatment/replicate sensitivity
attached_data_validation/                       DATA.xlsx splits, predictions, workbook and JSON reports
treatment_metadata_analysis/                    DATA(1).xlsx identity audit and treatment sensitivity

INSTALLATION AND START
----------------------
Use Python 3.12 or a compatible recent Python 3 release. From this directory:

    python -m pip install -r requirements.txt
    python RegressionAnalyzerPro.py

SHAP is optional and is not required for model fitting, validation, reporting, or
labelled importance outputs. To enable real SHAP integration, install shap separately.
Requirements include tested lower bounds and major-version upper bounds. This release
was tested with NumPy 2.2.5, pandas 2.3.2, scikit-learn 1.7.2, SciPy 1.16.2,
Matplotlib 3.10.3, openpyxl 3.1.5, Pillow 13.0.0, joblib 1.5.2 and threadpoolctl
3.6.0. Saved-model loading warns when the saved/current scikit-learn versions differ.

VERIFICATION STATUS
-------------------
See VERIFICATION_REPORT.json and the full release documentation for the complete
enforced 29-suite test and QA report, multi-OS CI, minimum-dependency, full-mode,
and SHAP verification results.

CITATION
--------
Elazab A (2026). Regression Analyzer Pro. https://github.com/elazabemah-commits/RegressionAnalyzerPro
