#!/usr/bin/env python3
"""
Regression Analyzer Pro
General-purpose regression desktop application: correlates ANY tabular
predictor matrix X (not only spectroscopy) with a response y.

Adapted from Spectral Analyzer Pro: identical modeling / validation logic.
The only conceptual difference: X is general tabular data (e.g. agronomic
traits, morphology, chemistry, sensor summaries), so the spectroscopy-only
preprocessing (SNV, MSC, Savitzky-Golay, derivatives, detrending) and the
wavelength machinery were removed. New analyses use Raw X followed by training-fold standardization.
Legacy Mean-Centering saved models remain supported for prediction compatibility.

Internal organization (canonical standalone single-file application):
- Dependency check & imports
- Statistical algorithms (preprocessing, metrics, feature selection, models)
- GUI dialogs (wizard, column selector, plot viewer)
- Main application class (RegressionAnalyzerApp)
  - Session log (records preprocessing, feature selection, nested-CV changes)
  - Methods text export + clipboard copy
The supplied requirements file, external-validation tool and enforced test suite
make this standalone package self-contained.
"""

import sys
import os

# ==============================================================================
# CHANGELOG
# ==============================================================================
# 2026-12-24  Comprehensive expert-audit remediation:
#   - Sanitized unique Excel sheet names; all-model importance export is covered.
#   - Corrected standalone PCR raw-input intercept reconstruction.
#   - Stepwise backward removal now iterates to a stable state with cycle protection.
#   - Later-repeat failures retain accurate completed counts and partial provenance.
#   - Full tree tuning uses repeated nested inner CV; Fast retains labelled holdouts.
#   - Outer-fold feature/hyperparameter stability summaries and GPR/MLP fit metadata.
#   - Conditional Y-scramble scope is explicit in GUI, JSON and displayed reports.
#   - Blank group labels are rejected; saved-model application-build warnings added.
#   - Helper-based internal separation preserves the standalone/saved-model contract.
# 2026-12-08  General-data adaptation (from Spectral Analyzer Pro):
#   A1  Program renamed to Regression Analyzer Pro; all UI strings updated.
#   A2  Spectroscopy-only preprocessing removed (SNV, MSC, Savitzky-Golay,
#       derivatives, baseline detrending). Only Raw and Mean Centering remain.
#   A3  Wavelength vector, Load Wavelengths tool and wavelength-aware plot
#       labels removed. Spectral Overview replaced by Data Overview.
#   A4  Interval (iPLS-style) renamed to Interval (block-based); identical math.
#   A5  All modeling, nested-CV, Golbraikh-Tropsha, Y-scramble, SHAP and
#       export logic unchanged.
# 2026-12-15  Field/physiological-data cleanup (format closed_pipeline_gen_v3):
#   B1  Collinearity elimination removed entirely (pairwise-correlation step +
#       iterative VIF). With a handful of field/physiological predictors the
#       machinery added per-repeat complexity, its 90% default could delete
#       correlated but meaningful traits, and per-repeat variable-set changes
#       made averaged repeat metrics inconsistent. PLSR / Ridge / ElasticNet
#       handle correlated X natively, so the protection was redundant here.
#   B2  Dead Savitzky-Golay parameters (sg_window / sg_poly) removed from
#       apply_preprocessing (kept 'for backward compatibility', but no saved
#       model or caller ever passed them).
#   B3  Saved-model version bumped to closed_pipeline_gen_v3. Models saved by
#       gen_v2 / gen_v1 still load (their extra metadata is simply ignored).
# 2026-12-15  Internal refactor (still closed_pipeline_gen_v3, no behavior change):
#   B4  Six near-identical hyperparameter grid searches consolidated into one
#       _cv_grid_search factory; squared Mahalanobis / feature-space distances computed
#       once and shared by both outlier rules; Pooled/Combined plot views share
#       one _plot_series helper; caution note added for external statistics on
#       small test sets (n < 20); remaining "chemometrics" wording rebranded;
#       dead pre-scaling removed from the Stepwise cross-validation branch.
# 2026-12-15  Final consolidation (still closed_pipeline_gen_v3, no behavior change):
#   B5  Model construction unified in one _make_model factory shared by the
#       deployment path, the Q² folds and the Y-scramble null models (the three
#       dispatch chains can no longer drift apart); tiny-n fallback documented
#       in the tree-parameter selector.
# 2026-12-20  Scientific validity release (nested Q², corrected VIP/pipelines, OLS inference)
# 2026-12-20  Responsiveness/performance build (closed_pipeline_gen_v3 models unchanged):
#   - Background model worker + main-thread queue updates + live progress and Cancel.
#   - Feature masks and splits cached per training split (no repeated iPLS per model).
#   - Fast Q² made genuinely fast and explicitly labelled; Full Q² policy unchanged.
#   - Fold scaling cached per grid search; BLAS threads limited during worker run.
# 2026-12-21  Scientific remediation:
#   - Undefined CCC/RPD/GT remain NaN/Undefined; NaN-safe best-repeat selection.
#   - Group-disjoint outer/inner validation and original-row traceability.
#   - Correct training-reference observation diagnostics and one-predictor support.
#   - Consistent standardized importance, strict external features and warning capture.
#   - Enforced tests, restored external-analysis tool and RAP_MODEL_6 payloads.
# 2026-12-21  Grouped inference and reporting remediation:
#   - Correct standardized X/y coefficients and rank-safe prespecified OLS inference.
#   - Whole-cluster bootstrap, group-mean Wilcoxon comparisons and explicit permutation designs.
#   - Group/sample preflight, group-aware provenance, Undefined failure reporting and RAP_MODEL_7.
#   - Independent all-recommendation, grouped-E2E, real-SHAP and Full-mode verification.
# 2026-12-22  Final ten-recommendation audit remediation:
#   - Group-aware residual plotting and complete terminal interval coverage.
#   - OLS-only design rank, full per-repeat adjusted-R2 provenance and exact kNN policy metadata.
#   - Content-addressed shared metadata and design-level Q2 memberships without model duplication.
#   - Undefined single-repeat SD, strict prediction schema/hash handling and shared equation/SHAP helpers.
# 2026-12-22  Comprehensive inference/provenance remediation:
#   - Reference-tested Holm/Bonferroni/BH helpers and explicit pairwise completion/failure accounting.
#   - Real predictor-scaled small-n Stepwise BIC penalty and exact 12<=n<50 CV-gate documentation.
#   - Full dataset SHA-256 with separate display prefix; removed obsolete prediction-table assignments.
# 2026-12-22  Final audit-priority remediation:
#   - Every planned pair is exported even when paired-repeat preflight fails.
#   - Stepwise backward elimination is explicitly p_remove-driven; BIC/CV are refreshed afterward.
#   - Calibration-only nested-Q2 model ranking is separate from exploratory holdout ranking.
#   - Small-cluster interval warnings, Stepwise screening-p-value disclosure and static-analysis CI.
# 2026-12-22  Statistical diagnostic display:
#   - Shared GUI/Excel checks show values, existing GT rules, mathematical domains and scope.
#   - Descriptive metrics have no invented quality cutoff; tuned parameters show actual grids.
# 2026-12-23  Publication-quality and engineering remediation:
#   - Averaged Q2/R2 baseline failures take precedence over representative-repeat GT.
#   - Sourced QSAR screens, context-dependent RPD bands, NRMSE/SD and user RMSE tolerances.
#   - Prespecified first-repeat deployment; external-best retained only for exploration.
#   - Feature selection/Stepwise/scaling nested inside every inner-tuning training fold.
#   - Numerical raw-equation parity, validation-overlap diagnostics and group-aware advice.
#   - Lossless overflow JSON for every workbook path; shared tool metrics and Matplotlib>=3.9.
# 2026-12-23  All twelve final-audit recommendations:
#   - Representative CI point estimates and intervals now use identical repeat predictions.
#   - Shared result contract supplies dynamic representative seeds and plot/report wording.
#   - Exploratory fields explicitly identify the external-best-R2 repeat and its GT provenance.
#   - Deterministic all-candidate Stepwise ranking is invariant to predictor enumeration order.
#   - Data preparation, repeat fitting/evaluation, result assembly, diagnostics and reporting
#     are separated; the former 835-line/F115 run core is now a compact orchestration layer.
#   - Three-OS CI and fixed-prediction independent-validation workflows remain explicit;
#     unexecuted native-OS and biological-validation boundaries are not misrepresented.
# 2026-12-22  Final semantic and engineering remediation:
#   - Calibration/validation prediction rows identify their actual representative repeat.
#   - Methods distinguishes representative and averaged Q2; no ambiguous best-Q2 label.
#   - External-best metadata is Undefined when no finite external R2 exists.
#   - Historical no-entry fallback superseded below by an honest intercept-only model.
#   - Misleading full_nested result alias retired; legacy UI snapshots remain readable.
#   - Prediction deployment and Stepwise orchestration decomposed into tested helpers.
# 2026-12-22  All ten final-audit priorities:
#   - Stepwise backward p-removal works at one/two predictors; empty selection is intercept-only.
#   - Calibration/external group rules, actual component metadata and model failure accounting.
#   - Calibration-domain prediction flags, stronger permutation defaults and shared tool metrics.
#   - High-complexity orchestration decomposed; full minimum-dependency CI and optional ID alignment.
# ==============================================================================
# Frozen one-file builds have no installed Python. Point Matplotlib at a
# writable folder before it is imported, or the window can fail to open.
if getattr(sys, "frozen", False):
    os.environ.setdefault("MPLBACKEND", "TkAgg")
    _mpl_dir = os.path.join(
        os.environ.get("TEMP") or os.environ.get("TMP") or ".",
        "RegressionAnalyzerPro_mpl",
    )
    os.makedirs(_mpl_dir, exist_ok=True)
    os.environ["MPLCONFIGDIR"] = _mpl_dir


# ==============================================================================
# STARTUP DEPENDENCY CHECK (prevents cryptic crashes on missing packages)
# ==============================================================================
def _check_dependencies():
    missing = []
    try:
        import tkinter as _tk
        from tkinter import messagebox as _mb
    except ImportError:
        print("ERROR: tkinter is not installed.")
        print("  Ubuntu/Debian: sudo apt install python3-tk")
        print("  Fedora:        sudo dnf install python3-tkinter")
        print("  macOS / Windows: included with official Python installers")
        sys.exit(1)

    required = [
        ("numpy", "numpy"),
        ("pandas", "pandas"),
        ("sklearn", "scikit-learn"),
        ("scipy", "scipy"),
        ("matplotlib", "matplotlib"),
        ("openpyxl", "openpyxl"),
        ("PIL", "pillow"),
        ("joblib", "joblib"),
        ("threadpoolctl", "threadpoolctl"),
    ]
    for mod, pkg in required:
        try:
            __import__(mod)
        except ImportError:
            missing.append(pkg)

    if missing:
        msg = "Missing required packages:\n\n" + "\n".join(f"• {p}" for p in missing)
        msg += "\n\nInstall with:\npip install -r requirements.txt"
        try:
            root = _tk.Tk()
            root.withdraw()
            _mb.showerror("Regression Analyzer Pro - Missing Packages", msg)
            root.destroy()
        except Exception:
            print("ERROR:", msg)
        sys.exit(1)


_check_dependencies()

# ==============================================================================
# REGULAR IMPORTS
# ==============================================================================

import math
import time
import queue
import threading
import hashlib
import uuid
import json
import functools
import warnings
import re
from pathlib import Path
import numpy as np
import pandas as pd
import tkinter as tk
from tkinter import ttk, filedialog, messagebox, scrolledtext

# Machine Learning & Regression Models
from sklearn.cross_decomposition import PLSRegression
from sklearn.decomposition import PCA
from sklearn.linear_model import LinearRegression, Ridge, Lasso, ElasticNet
from sklearn.svm import SVR
from sklearn.neighbors import KNeighborsRegressor
from sklearn.ensemble import (
    RandomForestRegressor,
    ExtraTreesRegressor,
    GradientBoostingRegressor,
)
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import RBF, ConstantKernel
from sklearn.neural_network import MLPRegressor
from sklearn.metrics import mean_squared_error, r2_score
import sklearn
from sklearn.model_selection import (
    KFold,
    GroupKFold,
    GroupShuffleSplit,
    train_test_split,
)
from sklearn.preprocessing import StandardScaler
from scipy.spatial.distance import cdist
from scipy.stats import t
from datetime import datetime

# SHAP for Explainable AI (optional)
try:
    import shap

    SHAP_AVAILABLE = True
except ImportError:
    SHAP_AVAILABLE = False

# Matplotlib for Interactive Plotting
import matplotlib

matplotlib.use("TkAgg", force=False)
import matplotlib.pyplot as plt
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.figure import Figure

# Literal imports so PyInstaller packs them into the portable executable.
# The branch is never executed at runtime (avoids a slow startup).
# Model-family capabilities; classical residual s/F are OLS-only despite descriptive adjusted R² elsewhere.
MODEL_SPECS = {
    "OLS MLR": {
        "linear": True,
        "tree": False,
        "classical_ols_inference": True,
        "tuning": "none",
        "target_scaling": False,
        "factory": "ols",
    },
    "PLSR (5 LV max)": {
        "linear": True,
        "tree": False,
        "classical_ols_inference": False,
        "tuning": "components",
        "target_scaling": False,
        "factory": "pls",
    },
    "PCR (5 PC + OLS)": {
        "linear": True,
        "tree": False,
        "classical_ols_inference": False,
        "tuning": "components",
        "target_scaling": False,
        "factory": "pcr",
    },
    "Ridge": {
        "linear": True,
        "tree": False,
        "classical_ols_inference": False,
        "tuning": "alpha",
        "target_scaling": True,
        "factory": "ridge",
    },
    "Lasso": {
        "linear": True,
        "tree": False,
        "classical_ols_inference": False,
        "tuning": "alpha",
        "target_scaling": True,
        "factory": "lasso",
    },
    "ElasticNet": {
        "linear": True,
        "tree": False,
        "classical_ols_inference": False,
        "tuning": "alpha",
        "target_scaling": True,
        "factory": "elastic",
    },
    "SVR (RBF)": {
        "linear": False,
        "tree": False,
        "classical_ols_inference": False,
        "tuning": "svr_C",
        "target_scaling": True,
        "factory": "svr",
    },
    "Random Forest": {
        "linear": False,
        "tree": True,
        "classical_ols_inference": False,
        "tuning": "tree",
        "target_scaling": False,
        "factory": "rf",
    },
    "Extra Trees": {
        "linear": False,
        "tree": True,
        "classical_ols_inference": False,
        "tuning": "tree",
        "target_scaling": False,
        "factory": "et",
    },
    "Gradient Boosting": {
        "linear": False,
        "tree": True,
        "classical_ols_inference": False,
        "tuning": "tree",
        "target_scaling": False,
        "factory": "gb",
    },
    "Gaussian Process (GPR)": {
        "linear": False,
        "tree": False,
        "classical_ols_inference": False,
        "tuning": "gpr_length",
        "target_scaling": True,
        "factory": "gpr",
    },
    "kNN Regressor (k by CV)": {
        "linear": False,
        "tree": False,
        "classical_ols_inference": False,
        "tuning": "k",
        "target_scaling": False,
        "factory": "knn",
    },
    "MLP / ANN": {
        "linear": False,
        "tree": False,
        "classical_ols_inference": False,
        "tuning": "mlp_alpha",
        "target_scaling": True,
        "factory": "mlp",
    },
    "Stepwise MLR": {
        "linear": True,
        "tree": False,
        "classical_ols_inference": False,
        "tuning": "none",
        "target_scaling": False,
        "factory": "stepwise",
    },
}
MODEL_REGISTRY = MODEL_SPECS
MODEL_NAMES = tuple(MODEL_SPECS)
_LINEAR_MODELS = frozenset(n for n in MODEL_NAMES if MODEL_REGISTRY[n]["linear"])


# Single source of truth for the MLP iteration budget (was 600/800/500 in three places).
_MLP_MAX_ITER = 800
APP_VERSION = "2026.12.24-all-audit-recommendations"
RESULT_CONTRACT_VERSION = "RAP_RESULT_CONTRACT_3"
SUMMARY_EXPORT_SCHEMA = "RAP_SUMMARY_3_EXTERNAL_BEST_STATE"
MODEL_FORMAT = "RAP_MODEL_7"
_REPEAT_METRICS = (
    "r2_train",
    "r2_adj",
    "rmsec",
    "nrmsec_sd",
    "q2_cv",
    "r2_ext",
    "ccc_ext",
    "rmsep",
    "nrmsep_sd",
    "rpd_ext",
)
_EXCEL_CELL_TEXT_LIMIT = 32767


class _RunCancelled(Exception):
    """Internal signal for user-requested cancellation."""


_ACTIVE_CANCEL_EVENT = None
_STAGE_HOOK = None
_STAGE_CONTEXT = ""


def _check_cancel():
    ev = _ACTIVE_CANCEL_EVENT
    if ev is not None and ev.is_set():
        raise _RunCancelled("Model run cancelled by user.")


def _notify_stage(message):
    _check_cancel()
    hook = _STAGE_HOOK
    if hook is not None:
        try:
            hook(f"{_STAGE_CONTEXT} | {message}" if _STAGE_CONTEXT else message)
        except Exception:
            pass


def _set_stage_context(message):
    global _STAGE_CONTEXT
    _STAGE_CONTEXT = message


# PyInstaller hidden-import declarations only: deliberately unreachable at runtime.
# Kept in this isolated block so the standalone application has no packaging dependency.
if False:
    import openpyxl  # noqa: F401
    import openpyxl.cell._writer  # noqa: F401
    import openpyxl.workbook  # noqa: F401
    import openpyxl.worksheet  # noqa: F401
    import PIL  # noqa: F401
    import PIL.Image  # noqa: F401
    import joblib  # noqa: F401,F811
    import threadpoolctl  # noqa: F401
    import matplotlib.backends.backend_tkagg  # noqa: F401
    import matplotlib.backends.backend_agg  # noqa: F401
    import matplotlib.backends._backend_tk  # noqa: F401
    import sklearn.utils._cython_blas  # noqa: F401
    import sklearn.utils._weight_vector  # noqa: F401
    import sklearn.neighbors._partition_nodes  # noqa: F401
    import sklearn.tree._utils  # noqa: F401
    import sklearn.metrics._pairwise_distances_reduction  # noqa: F401
    import scipy.special.cython_special  # noqa: F401
    import scipy.linalg.cython_blas  # noqa: F401
    import scipy.linalg.cython_lapack  # noqa: F401
    import scipy.sparse.csgraph._validation  # noqa: F401
    import shap.explainers  # noqa: F401
    import shap.explainers._tree  # noqa: F401
    import shap.explainers._linear  # noqa: F401
    import shap.explainers._kernel  # noqa: F401
    import numba  # noqa: F401
    import llvmlite  # noqa: F401
    import slicer  # noqa: F401
    import cloudpickle  # noqa: F401
    import tqdm  # noqa: F401
    # Explicit references document that these imports are intentional PyInstaller
    # declarations and let strict static analysis distinguish them from dead code.
    _hidden_import_references = (
        openpyxl.worksheet,
        PIL.Image,
        joblib,
        threadpoolctl,
        scipy.sparse.csgraph._validation,
        shap,
        numba,
        llvmlite,
        slicer,
        cloudpickle,
        tqdm,
    )


# ==============================================================================
# SHARED VALIDATION HELPERS
# ==============================================================================
def _group_codes(groups, n_expected=None):
    """Return integer group codes, rejecting missing group labels."""
    if groups is None:
        return None
    arr = np.asarray(groups, dtype=object).ravel()
    if n_expected is not None and len(arr) != n_expected:
        raise ValueError("Group labels must match the number of samples.")
    codes, uniques = pd.factorize(arr, sort=False)
    if np.any(codes < 0):
        raise ValueError("Group/block labels cannot be missing.")
    if len(uniques) < 2:
        raise ValueError("At least two distinct groups/blocks are required.")
    return codes.astype(int)


def _effective_cv_folds(y, n_splits, groups=None):
    """Actual fold count after sample/group limits, without hiding the reduction."""
    y = np.asarray(y).ravel()
    available = (
        len(y)
        if groups is None
        else len(np.unique(_group_codes(groups, len(y))))
    )
    return min(int(n_splits), int(available))


def _split_digest(train_ids, test_ids):
    """Full SHA-256 for representative train/test membership and original row IDs."""
    digest = hashlib.sha256()
    for label, values in (("train", train_ids), ("test", test_ids)):
        arr = np.ascontiguousarray(np.asarray(values, dtype=np.int64))
        digest.update(f"{label}:{arr.shape}:{arr.dtype}\n".encode("utf-8"))
        digest.update(arr.tobytes())
    return digest.hexdigest()


def _json_provenance_digest(value):
    payload = json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False)
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def _compact_q2_provenance(provenance, registry):
    """Deduplicate full outer memberships while retaining model-specific inner tuning."""
    design_folds = []
    compact_folds = []
    model_specific = {
        "inner_tuning", "chosen_alpha", "chosen_n_components",
        "actual_fitted_n_components", "chosen_tree", "selected_feature_names",
        "n_selected_features", "feature_selection_status",
        "feature_selection_applied", "optimized_model_provenance",
    }
    for fold in provenance.get("outer_folds", []):
        design_folds.append(
            {k: v for k, v in fold.items() if k not in model_specific}
        )
        compact_folds.append(
            {
                k: v
                for k, v in fold.items()
                if k not in ("train_local_indices", "validation_local_indices")
            }
        )
    design = {
        "requested_outer_folds": provenance.get("requested_outer_folds"),
        "actual_outer_folds": provenance.get("actual_outer_folds"),
        "status": provenance.get("status"),
        "all_rows_predicted_exactly_once": provenance.get(
            "all_rows_predicted_exactly_once"
        ),
        "outer_folds": design_folds,
    }
    digest = _json_provenance_digest(design)
    registry.setdefault(digest, design)
    compact = {
        k: v for k, v in provenance.items() if k != "outer_folds"
    }
    compact["outer_design_sha256"] = digest
    compact["outer_folds"] = compact_folds
    return compact


def _seeded_subsample_indices(n_rows, max_rows, seed=2026):
    """Sorted, reproducible row indices; never silently uses the first max_rows."""
    n_rows, max_rows = int(n_rows), int(max_rows)
    if n_rows < 1 or max_rows < 1:
        raise ValueError("Subsample dimensions must be positive.")
    if n_rows <= max_rows:
        return np.arange(n_rows, dtype=int)
    rng = np.random.RandomState(int(seed))
    return np.sort(rng.choice(n_rows, size=max_rows, replace=False).astype(int))


def _robust_mad_z(values):
    """Robust z-scores with a relative, scale-aware numerical floor."""
    arr = np.asarray(values, dtype=float).ravel()
    median = float(np.median(arr))
    mad = float(np.median(np.abs(arr - median)))
    magnitude = max(float(np.max(np.abs(arr))), np.finfo(float).tiny)
    floor = max(np.finfo(float).eps * magnitude * 100.0, np.finfo(float).tiny)
    return 0.6745 * (arr - median) / max(mad, floor)


def _repeat_metric_summary(values, n_repeats):
    """NaN-safe mean and descriptive population SD across repeats.

    SD is undefined with fewer than two finite repeats or when any non-NaN
    repeat is infinite. It is not an independent-sample standard error.
    """
    arr = np.asarray(values, dtype=float).ravel()
    not_nan = ~np.isnan(arr)
    finite = np.isfinite(arr)
    mean = float(np.mean(arr[not_nan])) if np.any(not_nan) else float("nan")
    finite_values = arr[finite]
    sd = (
        float(np.std(finite_values, ddof=0))
        if len(finite_values) >= 2 and int(n_repeats) > 1
        and len(finite_values) == int(np.sum(not_nan))
        else float("nan")
    )
    return {
        "mean": mean,
        "std": sd,
        "n_completed": int(len(arr)),
        "n_not_nan": int(np.sum(not_nan)),
        "n_finite": int(np.sum(finite)),
    }


def select_repeat_candidates(candidates):
    """Return (prespecified representative, exploratory external-best or None).

    The representative is always the first completed repeat (seed 42 in normal
    runs), chosen without inspecting any fit or validation metric. External-best
    is retained only for explicitly exploratory descriptive columns. If every
    external R² is nonfinite, no external-best repeat exists and None is returned.
    """
    if not candidates:
        raise ValueError("No completed model repeats are available.")
    representative = candidates[0]
    finite = [c for c in candidates if np.isfinite(_metric_float(c.get("r2_ext")))]
    external_best = max(finite, key=lambda c: float(c["r2_ext"])) if finite else None
    return representative, external_best


def _extended_tree_grid(ui):
    """Current option name with legacy UI-snapshot compatibility."""
    return bool(ui.get("extended_tree_grid", ui.get("full_nested", False)))


def _cv_splits(X, y, n_splits, seed=42, groups=None):
    """Create shuffled sample CV or group-disjoint CV splits."""
    y = np.asarray(y).ravel()
    codes = _group_codes(groups, len(y)) if groups is not None else None
    if codes is None:
        n_splits = min(int(n_splits), len(y))
        if n_splits < 2:
            return []
        return list(
            KFold(n_splits=n_splits, shuffle=True, random_state=seed).split(X, y)
        )
    n_splits = min(int(n_splits), len(np.unique(codes)))
    if n_splits < 2:
        return []
    cv = GroupKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    return list(cv.split(X, y, codes))


def _holdout_split(X, y, test_size=0.3, seed=42, groups=None):
    """Training-only holdout, optionally keeping groups disjoint."""
    codes = _group_codes(groups, len(y)) if groups is not None else None
    if codes is None:
        return train_test_split(
            np.arange(len(y)), test_size=test_size, random_state=seed
        )
    splitter = GroupShuffleSplit(n_splits=1, test_size=test_size, random_state=seed)
    return next(splitter.split(X, y, codes))


def _group_level_map(labels, codes):
    """JSON-serializable mapping from internal group codes to original labels."""
    if labels is None or codes is None:
        return {}
    labels = np.asarray(labels, dtype=object).ravel()
    codes = np.asarray(codes, dtype=int).ravel()
    return {
        str(int(code)): str(labels[np.flatnonzero(codes == code)[0]])
        for code in np.unique(codes)
    }


def _validate_group_cv_design(X, y, groups, n_splits, seed, context):
    """Reject grouped designs that cannot support the requested nested procedure."""
    codes = _group_codes(groups, len(y))
    splits = _cv_splits(X, y, n_splits, seed, codes)
    if len(splits) < 2:
        raise ValueError(f"{context}: at least two grouped CV folds are required.")
    for fold_no, (train_idx, _) in enumerate(splits, 1):
        n_train_groups = len(np.unique(codes[train_idx]))
        if n_train_groups < 2:
            raise ValueError(
                f"{context}: outer fold {fold_no} leaves only {n_train_groups} "
                "training group. Add groups or reduce the test fraction/CV folds."
            )
    return True


def _permute_response(y, groups=None, seed=42, design="auto"):
    """Permute y using an explicit exchangeability design.

    Within-group mode preserves each group's response multiset. Whole-group mode
    permutes complete equal-sized response vectors among groups. Auto selects
    within-group restriction for grouped data and unrestricted rows otherwise.
    """
    y = np.asarray(y, dtype=float).ravel()
    rng = np.random.RandomState(seed)
    codes = _group_codes(groups, len(y)) if groups is not None else None
    selected = design
    if selected == "auto":
        selected = "within_groups" if codes is not None else "unrestricted"
    if selected == "unrestricted":
        return rng.permutation(y), "unrestricted_rows"
    if codes is None:
        raise ValueError(f"Permutation design '{selected}' requires group labels.")
    indices = [np.flatnonzero(codes == code) for code in np.unique(codes)]
    if selected == "within_groups":
        if not any(len(idx) > 1 for idx in indices):
            raise ValueError(
                "Within-group permutation is impossible when every group has one row; "
                "use whole-group permutation or an unrestricted design if justified."
            )
        out = y.copy()
        for idx in indices:
            if len(idx) > 1:
                out[idx] = rng.permutation(y[idx])
        return out, "within_group_restricted"
    if selected == "whole_groups":
        sizes = {len(idx) for idx in indices}
        if len(sizes) != 1:
            raise ValueError(
                "Whole-group response-vector permutation requires equal group sizes."
            )
        order = rng.permutation(len(indices))
        out = y.copy()
        for target, source in enumerate(order):
            out[indices[target]] = y[indices[source]]
        return out, "whole_group_response_vectors"
    raise ValueError(f"Unknown permutation design: {design}")


def _warning_dicts(caught, repeat=None):
    """Convert numerical/optimizer warnings into serializable result metadata."""
    interesting = {"ConvergenceWarning", "RuntimeWarning", "UserWarning"}
    rows = []
    for item in caught:
        category = item.category.__name__
        if category not in interesting:
            continue
        row = {"category": category, "message": str(item.message)}
        if repeat is not None:
            row["repeat_zero_based"] = int(repeat)
        rows.append(row)
    return rows


# ==============================================================================
# STATISTICAL ALGORITHMS & PREPROCESSING
# ==============================================================================


def apply_preprocessing(X_df, method="Raw"):
    """Applies the selected preprocessing method to the predictor matrix.
    Only general-purpose methods are offered:
      - Raw           : data used as-is (non-numeric cells become NaN so a stray
                        string does not crash the pipeline).
      - Mean Centering: column means subtracted; the reference mean is always
                        estimated on training data only (never on test data).
    """
    # Safe conversion: strings / empty cells become NaN instead of raising
    X_num = X_df.apply(pd.to_numeric, errors="coerce")
    X = X_num.values.astype(float).copy()
    X[~np.isfinite(X)] = np.nan

    if method == "Mean Centering":
        X_proc = X - np.mean(X, axis=0, keepdims=True)
    else:
        X_proc = X

    return pd.DataFrame(X_proc, index=X_df.index, columns=X_df.columns)


def kennard_stone_split(X, test_size=0.25):
    """Kennard-Stone on unit-invariant standardized X; constant columns contribute zero."""
    X = np.asarray(X, dtype=float)
    X_scaled = StandardScaler().fit_transform(X)
    n_samples = X_scaled.shape[0]
    if n_samples < 3:
        raise ValueError("At least 3 samples are required for a train/test split.")
    n_test = max(1, int(np.floor(n_samples * test_size)))
    n_test = min(n_test, n_samples - 2)

    distances = cdist(X_scaled, X_scaled, metric="euclidean")
    np.fill_diagonal(distances, -1.0)
    i, j = np.unravel_index(np.argmax(distances, axis=None), distances.shape)
    selected = [int(i), int(j)]
    remaining = [k for k in range(n_samples) if k not in selected]

    while len(selected) < (n_samples - n_test):
        sub_dist = distances[remaining][:, selected]
        min_dists = np.min(sub_dist, axis=1)
        next_point = remaining[np.argmax(min_dists)]
        selected.append(next_point)
        remaining.remove(next_point)

    return selected, remaining


def concordance_correlation_coefficient(y_true, y_pred):
    """Lin's CCC; NaN when concordance is undefined."""
    y_t = np.asarray(y_true, dtype=float).ravel()
    y_p = np.asarray(y_pred, dtype=float).ravel()
    if len(y_t) != len(y_p):
        raise ValueError("CCC requires matching target and prediction lengths.")
    if len(y_t) < 2 or not np.all(np.isfinite(y_t)) or not np.all(np.isfinite(y_p)):
        return float("nan")
    var_true = np.var(y_t, ddof=0)
    var_pred = np.var(y_p, ddof=0)
    if var_true <= 0 or var_pred <= 0:
        return float("nan")
    mean_true = np.mean(y_t)
    mean_pred = np.mean(y_p)
    cov = np.mean((y_t - mean_true) * (y_p - mean_pred))
    denominator = var_true + var_pred + (mean_true - mean_pred) ** 2
    return float(2 * cov / denominator) if denominator > 0 else float("nan")


def calculate_rpd(y_true, rmse):
    """Sample-SD/RMSE ratio; NaN when RPD is undefined."""
    y_t = np.asarray(y_true, dtype=float).ravel()
    if len(y_t) < 2 or rmse is None:
        return float("nan")
    try:
        rmse = float(rmse)
    except (TypeError, ValueError):
        return float("nan")
    if np.isnan(rmse) or rmse < 0 or not np.all(np.isfinite(y_t)):
        return float("nan")
    sd = float(np.std(y_t, ddof=1))
    if not np.isfinite(sd) or sd <= 0:
        return float("nan")
    if rmse == 0:
        return float("inf")
    return float(sd / rmse)


def adjusted_r2(r2, n, p):
    """Adjusted R2; NaN when residual degrees of freedom are non-positive."""
    if not np.isfinite(r2) or n - p - 1 <= 0:
        return float("nan")
    return float(1.0 - ((1.0 - r2) * (n - 1) / (n - p - 1)))


def _undefined_gt(reason):
    return {
        "r2": float("nan"),
        "k": float("nan"),
        "k_prime": float("nan"),
        "r2_0": float("nan"),
        "r2_0_prime": float("nan"),
        "diff_r2_abs": float("nan"),
        "diff_r2_prime_abs": float("nan"),
        "diff_r2_rel": float("nan"),
        "diff_r2_prime_rel": float("nan"),
        "passed": False,
        "status": "Undefined",
        "reason": reason,
    }


def golbraikh_tropsha_criteria(y_true, y_pred):
    """Classic absolute-difference Golbraikh-Tropsha criteria."""
    y_t = np.asarray(y_true, dtype=float).ravel()
    y_p = np.asarray(y_pred, dtype=float).ravel()
    if len(y_t) != len(y_p):
        raise ValueError("GT criteria require matching target and prediction lengths.")
    if len(y_t) < 2 or not np.all(np.isfinite(y_t)) or not np.all(np.isfinite(y_p)):
        return _undefined_gt("Nonfinite values or fewer than two paired observations.")
    if np.std(y_t) <= 0 or np.std(y_p) <= 0:
        return _undefined_gt(
            "GT criteria are undefined for constant targets or predictions."
        )
    r2 = float(r2_score(y_t, y_p))
    sum_yp2 = np.sum(y_p**2)
    sum_yt2 = np.sum(y_t**2)
    ss_t = np.sum((y_t - np.mean(y_t)) ** 2)
    ss_p = np.sum((y_p - np.mean(y_p)) ** 2)
    if min(sum_yp2, sum_yt2, ss_t, ss_p) <= 0:
        return _undefined_gt("A zero denominator prevents GT calculation.")
    k = float(np.sum(y_t * y_p) / sum_yp2)
    r2_0 = float(1 - np.sum((y_t - k * y_p) ** 2) / ss_t)
    k_prime = float(np.sum(y_t * y_p) / sum_yt2)
    r2_0_prime = float(1 - np.sum((y_p - k_prime * y_t) ** 2) / ss_p)
    diff = float(abs(r2 - r2_0))
    diff_prime = float(abs(r2 - r2_0_prime))
    passed = bool(
        r2 > 0.6
        and diff < 0.1
        and diff_prime < 0.1
        and 0.85 <= k <= 1.15
        and 0.85 <= k_prime <= 1.15
    )
    return {
        "r2": r2,
        "k": k,
        "k_prime": k_prime,
        "r2_0": r2_0,
        "r2_0_prime": r2_0_prime,
        "diff_r2_abs": diff,
        "diff_r2_prime_abs": diff_prime,
        "diff_r2_rel": float(diff / r2) if r2 > 0 else float("nan"),
        "diff_r2_prime_rel": float(diff_prime / r2) if r2 > 0 else float("nan"),
        "passed": passed,
        "status": "Passed" if passed else "Check",
        "reason": "",
    }


def gt_status(gt):
    return str(gt.get("status", "Passed" if gt.get("passed") else "Check"))


def _standardize_stepwise_inputs(X, y):
    """Training-only numerical conditioning for selection; returned indices refer to original X."""
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=float).ravel()
    Xs = StandardScaler().fit_transform(X)
    y_mean = float(np.mean(y))
    y_sd = float(np.std(y, ddof=0))
    ys = (y - y_mean) / (y_sd if np.isfinite(y_sd) and y_sd > 0 else 1.0)
    return Xs, ys


def _stable_ols_pvalues(X_design, coefficients, rss, df_resid):
    """Full-rank SVD covariance and classical t tests without absolute SE offsets."""
    design = np.asarray(X_design, dtype=float)
    coefs = np.asarray(coefficients, dtype=float).ravel()
    if df_resid <= 0 or not np.isfinite(rss) or rss <= 0:
        return None
    try:
        _, singular, vt = np.linalg.svd(design, full_matrices=False)
    except np.linalg.LinAlgError:
        return None
    if len(singular) != design.shape[1] or singular[0] <= 0:
        return None
    tolerance = max(design.shape) * np.finfo(float).eps * singular[0]
    if int(np.sum(singular > tolerance)) != design.shape[1]:
        return None
    covariance_diag = np.sum((vt / singular[:, None]) ** 2, axis=0)
    se = np.sqrt(np.maximum(0.0, (rss / df_resid) * covariance_diag))
    if len(se) != len(coefs) or not np.all(np.isfinite(se)):
        return None
    with np.errstate(divide="ignore", invalid="ignore"):
        t_stats = np.divide(
            coefs,
            se,
            out=np.sign(coefs) * np.inf,
            where=se > 0,
        )
    p_values = 2 * (1 - t.cdf(np.abs(t_stats), df_resid))
    return p_values if np.all(np.isfinite(p_values)) else None


def stepwise_bic_from_rss(rss, n_samples, n_predictors, bic_extra=0.0):
    """BIC with an optional per-predictor small-sample penalty.

    The intercept-only null has n_predictors=0 and therefore no extra penalty.
    Unlike a constant additive term, this changes entry/removal decisions.
    """
    n_samples = int(n_samples)
    n_predictors = int(n_predictors)
    if n_samples < 2 or n_predictors < 0 or bic_extra < 0:
        raise ValueError("Invalid Stepwise BIC dimensions or penalty.")
    return float(
        n_samples * np.log(max(float(rss), 1e-300) / n_samples)
        + (n_predictors + 1 + float(bic_extra) * n_predictors) * np.log(n_samples)
    )


def stepwise_state_bic_cv(
    X, y, features, bic_extra, use_cv_gate, groups=None, standardize=True
):
    """BIC and quick-CV for an explicit feature set in stable scaled coordinates."""
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=float).ravel()
    if standardize:
        X, y = _standardize_stepwise_inputs(X, y)
    n = len(y)
    if not features:
        null_rss = float(np.sum((y - np.mean(y)) ** 2))
        return stepwise_bic_from_rss(null_rss, n, 0, bic_extra), -float("inf")
    Xs = X[:, list(features)]
    lr = LinearRegression().fit(Xs, y)
    rss = float(np.sum((y - lr.predict(Xs)) ** 2))
    bic = stepwise_bic_from_rss(rss, n, len(features), bic_extra)
    cv_score = -float("inf")
    if use_cv_gate and n >= 8:
        yh = np.zeros_like(y)
        for tr, va in _cv_splits(Xs, y, min(3, max(2, n // 6)), 42, groups):
            yh[va] = LinearRegression().fit(Xs[tr], y[tr]).predict(Xs[va])
        cv_score = float(r2_score(y, yh))
    return float(bic), float(cv_score)


def stepwise_policy(n_samples, n_features, max_vars=15, p_enter=0.05):
    """Return the executable sample-size policy used by Stepwise selection."""
    n_samples = int(n_samples)
    n_features = int(n_features)
    if n_samples < 2 or n_features < 1 or max_vars < 1 or not 0 < p_enter < 1:
        raise ValueError("Invalid Stepwise policy dimensions or entry threshold.")
    safe_max = max(1, min(int(max_vars), max(1, n_samples // 8), n_features))
    if n_samples < 30:
        safe_max = min(safe_max, 2)
    elif n_samples < 50:
        safe_max = min(safe_max, 3)
    elif n_samples < 80:
        safe_max = min(safe_max, 4)
    effective_p_enter = float(p_enter)
    if n_samples < 40:
        effective_p_enter = min(effective_p_enter, 0.005)
    elif n_samples < 80:
        effective_p_enter = min(effective_p_enter, 0.02)
    return {
        "variable_cap": safe_max,
        "effective_p_enter": effective_p_enter,
        "bic_extra": 2.0 if n_samples < 40 else (1.0 if n_samples < 80 else 0.0),
        "use_cv_gate": 12 <= n_samples < 50,
    }


def _stepwise_feature_digest(X, feature):
    """Content address used only as a deterministic final tie-breaker."""
    values = np.ascontiguousarray(X[:, int(feature)], dtype=float)
    return hashlib.sha256(values.tobytes()).hexdigest()


def _stepwise_quick_cv(X, y, features, groups=None):
    """Quick training-only CV gate; all inputs are already standardized."""
    if len(features) == 0 or len(y) < 8:
        return -np.inf
    try:
        n_splits = min(3, max(2, len(y) // 6))
        y_hat = np.zeros_like(y)
        Xf = X[:, features]
        for tr, va in _cv_splits(Xf, y, n_splits, 42, groups):
            lr = LinearRegression()
            lr.fit(Xf[tr], y[tr])
            y_hat[va] = lr.predict(Xf[va])
        return float(r2_score(y, y_hat)) if np.std(y) > 0 else -np.inf
    except _RunCancelled:
        raise
    except (ValueError, np.linalg.LinAlgError, FloatingPointError):
        return -np.inf


def _stepwise_forward_candidates(
    X, y, current_features, best_bic, best_cv, policy, groups=None
):
    """Evaluate every eligible forward candidate before deterministic ranking."""
    candidates = []
    n_samples, n_features = X.shape
    remaining = [f for f in range(n_features) if f not in current_features]
    for feature in remaining:
        _check_cancel()
        trial_features = current_features + [feature]
        X_sub = X[:, trial_features]
        X_design = np.hstack([np.ones((n_samples, 1)), X_sub])
        try:
            lr = LinearRegression(fit_intercept=True)
            lr.fit(X_sub, y)
            resid = y - lr.predict(X_sub)
            rss = float(np.sum(resid ** 2))
            df = n_samples - len(trial_features) - 1
            if df <= 0 or rss <= 0:
                continue
            bic = stepwise_bic_from_rss(
                rss, n_samples, len(trial_features), policy["bic_extra"]
            )
            coefs_full = np.append([lr.intercept_], lr.coef_)
            p_vals = _stable_ols_pvalues(X_design, coefs_full, rss, df)
            if p_vals is None or len(p_vals) != len(coefs_full):
                continue
            p_value = float(p_vals[-1])
            if (
                not np.isfinite(p_value)
                or p_value > policy["effective_p_enter"]
                or bic >= best_bic
            ):
                continue
            cv_score = -np.inf
            if policy["use_cv_gate"]:
                cv_score = _stepwise_quick_cv(X, y, trial_features, groups)
                if cv_score < best_cv - 1e-4:
                    continue
            candidates.append(
                {
                    "feature": int(feature),
                    "p_value": p_value,
                    "bic": float(bic),
                    "cv": float(cv_score),
                    "feature_digest": _stepwise_feature_digest(X, feature),
                }
            )
        except _RunCancelled:
            raise
        except (ValueError, np.linalg.LinAlgError, FloatingPointError):
            continue
    return candidates


def _stepwise_backward_refresh(
    X, y, current_features, best_bic, best_cv, p_remove, policy, groups=None
):
    """Iterate p-removal to a stable state, then retain refreshed BIC/CV values."""
    features = list(current_features)
    removed_any = False
    while features:
        _check_cancel()
        X_sub = X[:, features]
        X_design = np.hstack([np.ones((len(y), 1)), X_sub])
        try:
            lr = LinearRegression(fit_intercept=True).fit(X_sub, y)
            rss = float(np.sum((y - lr.predict(X_sub)) ** 2))
            df = len(y) - len(features) - 1
            if df <= 0:
                break
            coefs_full = np.append([lr.intercept_], lr.coef_)
            p_vals = _stable_ols_pvalues(X_design, coefs_full, rss, df)
            if p_vals is None:
                break
            # Exact ties select the earliest-entered feature. Each removal reduces
            # the state size, so this backward phase cannot cycle.
            worst_idx = int(np.argmax(p_vals[1:]))
            if p_vals[1:][worst_idx] <= p_remove:
                break
            features.pop(worst_idx)
            removed_any = True
            best_bic, best_cv = stepwise_state_bic_cv(
                X, y, features, policy["bic_extra"], policy["use_cv_gate"],
                groups, standardize=False,
            )
        except _RunCancelled:
            raise
        except (ValueError, np.linalg.LinAlgError, FloatingPointError):
            break
    return features, best_bic, best_cv, removed_any


def stepwise_regression_fit(
    X, y, max_vars=15, p_enter=0.05, p_remove=0.10, return_trace=False, groups=None
):
    """Stabilized forward-backward stepwise MLR for small samples.
    - Strict variable caps (n//8, max 2 below n=30, max 3 below n=50).
    - Stricter p-enter on small n.
    - Forward candidates are filtered by absolute entry gates, then ranked by
      p-value, BIC, CV and feature-content digest, independent of column order.
      Entry requires p-enter, BIC improvement and, exactly when 12 <= n < 50,
      improvement in a quick internal CV Q².
    - Backward removal is authorized only by p_remove and repeats until no
      remaining eligible predictor exceeds that threshold; BIC/CV state is refreshed
      after every removal and is not a second removal gate. Outer forward/backward
      cycles stop if a previously visited feature set is encountered.
    - Selection p-values are screening criteria, not confirmatory post-selection
      inference for the final selected model.
    - If no predictor remains, an intercept-only model is fitted downstream; no
      arbitrary univariate predictor is forced into the model.
    """
    _check_cancel()
    _notify_stage("Stepwise variable selection")
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=float).ravel()
    X, y = _standardize_stepwise_inputs(X, y)
    policy = stepwise_policy(X.shape[0], X.shape[1], max_vars, p_enter)

    current_features = []
    trace = []
    removed_events = []
    null_rss = float(np.sum((y - np.mean(y)) ** 2))
    best_bic = stepwise_bic_from_rss(
        null_rss, len(y), 0, policy["bic_extra"]
    )
    best_cv = -np.inf
    seen_states = {()}

    for _ in range(policy["variable_cap"]):
        _check_cancel()
        candidates = _stepwise_forward_candidates(
            X, y, current_features, best_bic, best_cv, policy, groups
        )
        if not candidates:
            break
        chosen = min(
            candidates,
            key=lambda c: (
                c["p_value"], c["bic"], -c["cv"], c["feature_digest"]
            ),
        )
        current_features.append(chosen["feature"])
        best_bic = chosen["bic"]
        if policy["use_cv_gate"]:
            best_cv = chosen["cv"]
        current_features, best_bic, best_cv, removed = _stepwise_backward_refresh(
            X,
            y,
            current_features,
            best_bic,
            best_cv,
            p_remove,
            policy,
            groups,
        )
        removed_events.append(bool(removed))
        trace.append((list(current_features), float(best_bic), float(best_cv)))
        state = tuple(sorted(current_features))
        if state in seen_states:
            break
        seen_states.add(state)

    # Empty selection is a supported scientific state, not an error and not a
    # license to choose a predictor by a weaker post-hoc rule.
    return (
        (current_features, trace, removed_events) if return_trace else current_features
    )

class InterceptOnlyRegressor:
    """Honest no-supported-predictor model: training-mean predictions only."""

    def fit(self, X, y):
        X = np.asarray(X, dtype=float)
        y = np.asarray(y, dtype=float).ravel()
        if X.ndim != 2 or X.shape[1] != 0 or len(X) != len(y) or not len(y):
            raise ValueError("Intercept-only fitting requires n>0 and a zero-column X.")
        if not np.all(np.isfinite(y)):
            raise ValueError("Intercept-only fitting requires a finite response.")
        self.intercept_ = float(np.mean(y))
        self.coef_ = np.empty(0, dtype=float)
        self.n_features_in_ = 0
        return self

    def predict(self, X):
        X = np.asarray(X, dtype=float)
        if X.ndim != 2 or X.shape[1] != 0:
            raise ValueError("Intercept-only prediction requires a zero-column X.")
        return np.full(X.shape[0], self.intercept_, dtype=float)


class PipelinePCARegression:
    """Helper wrapper for Principal Component Regression (PCR)."""

    def __init__(self, max_components=5):
        self.max_components = max_components
        self.pca = None
        self.ols = LinearRegression()

    def fit(self, X, y):
        n_samples, n_features = X.shape
        n_comp = max(1, min(self.max_components, n_samples - 1, n_features))
        self.actual_n_components_ = int(n_comp)
        self.pca = PCA(n_components=n_comp)
        X_pca = self.pca.fit_transform(X)
        self.ols.fit(X_pca, y)
        self.coef_ = np.dot(self.ols.coef_.reshape(1, -1), self.pca.components_).ravel()
        # PCA scores are computed from X - pca.mean_; include that offset when
        # exposing coefficients/intercept in the wrapper's original X coordinates.
        self.intercept_ = float(
            self.ols.intercept_ - np.dot(self.pca.mean_, self.coef_)
        )
        return self

    def predict(self, X):
        X_pca = self.pca.transform(X)
        return self.ols.predict(X_pca)


class SafePLSRegression:
    """PLSR wrapper ensuring component safety."""

    def __init__(self, max_components=5):
        self.max_components = max_components
        self.pls = None

    def fit(self, X, y):
        n_samples, n_features = X.shape
        n_comp = max(1, min(self.max_components, n_samples - 1, n_features))
        self.actual_n_components_ = int(n_comp)
        self.pls = PLSRegression(n_components=n_comp)
        self.pls.fit(X, y)
        self.coef_ = np.asarray(self.pls.coef_).ravel()
        if hasattr(self.pls, "intercept_"):
            self.intercept_ = float(np.asarray(self.pls.intercept_).ravel()[0])
        else:
            y_mean = np.asarray(
                getattr(self.pls, "y_mean_", getattr(self.pls, "_y_mean", 0.0))
            ).ravel()
            x_mean = np.asarray(
                getattr(
                    self.pls,
                    "x_mean_",
                    getattr(self.pls, "_x_mean", np.zeros(self.coef_.shape)),
                )
            ).ravel()
            self.intercept_ = (
                float(y_mean[0] - np.dot(x_mean, self.coef_)) if y_mean.size else 0.0
            )
        return self

    def predict(self, X):
        return self.pls.predict(X).ravel()


def _mahalanobis_distances(
    X, X_reference=None, regularization=1e-8, return_status=False
):
    """Mahalanobis distances with explicit covariance-rank/regularization status."""
    X = np.asarray(X, dtype=float)
    if X.ndim == 1:
        X = X.reshape(-1, 1)
    reference = X if X_reference is None else np.asarray(X_reference, dtype=float)
    if reference.ndim == 1:
        reference = reference.reshape(-1, 1)
    if reference.ndim != 2 or X.ndim != 2 or reference.shape[1] != X.shape[1]:
        raise ValueError(
            "Mahalanobis inputs must have matching two-dimensional feature layouts."
        )
    if (
        len(reference) < 2
        or not np.all(np.isfinite(reference))
        or not np.all(np.isfinite(X))
    ):
        raise ValueError(
            "Mahalanobis distances require finite values and at least two reference rows."
        )
    if regularization < 0:
        raise ValueError("Mahalanobis regularization must be nonnegative.")
    mu = np.mean(reference, axis=0)
    cov = np.atleast_2d(np.cov(reference, rowvar=False))
    p = reference.shape[1]
    rank = int(np.linalg.matrix_rank(cov))
    condition = float(np.linalg.cond(cov))
    classical_inverse = bool(rank == p and np.isfinite(condition) and condition < 1e12)
    if classical_inverse:
        inv_cov = np.linalg.inv(cov)
    else:
        scale = max(float(np.trace(cov)) / max(1, p), np.finfo(float).eps)
        inv_cov = np.linalg.pinv(cov + np.eye(p) * regularization * scale)
    diff = X - mu
    t2 = np.sum(diff @ inv_cov * diff, axis=1)
    distances = np.sqrt(np.maximum(t2, 0))
    status = {
        "covariance_rank": rank,
        "covariance_dimension": int(p),
        "covariance_condition": condition,
        "regularized_inverse": not classical_inverse,
        "f_limit_applicable": bool(classical_inverse and len(reference) > p + 1),
    }
    if return_status:
        return distances, t2, status
    return distances, t2


def mahalanobis_observation_limit(n_reference, p, alpha=0.05):
    """Classical new-observation squared-Mahalanobis F control limit.

    Valid only for a full-rank, unregularized reference covariance with valid
    degrees of freedom. Callers must check those conditions separately.
    """
    from scipy.stats import f as f_dist

    if n_reference <= p + 1 or p < 1:
        return float("nan")
    return float(
        (p * (n_reference + 1) * (n_reference - 1) / (n_reference * (n_reference - p)))
        * f_dist.ppf(1 - alpha, p, n_reference - p)
    )


def detect_outliers_residual_leverage(
    y_true,
    y_pred,
    X,
    residual_z=3.0,
    t2_threshold=None,
    X_reference=None,
    return_status=False,
    groups=None,
):
    """Flag residual and upper-tail distance diagnostics with explicit status.

    The optional status distinguishes complete diagnostics, residual-only output
    after distance failure, and diagnostics unavailable because n < 5. The F
    limit is used only with a full-rank, unregularized training covariance.
    """
    y_true = np.asarray(y_true, dtype=float).ravel()
    y_pred = np.asarray(y_pred, dtype=float).ravel()
    X = np.asarray(X, dtype=float)
    if X.ndim == 1:
        X = X.reshape(-1, 1)
    n = len(y_true)
    if groups is not None:
        _group_codes(groups, n)
    status = {
        "status": "complete",
        "error": "",
        "dependence_design": (
            "grouped_descriptive_distance_only" if groups is not None else "unrestricted_rows"
        ),
        "limit_basis": "not_calculated",
        "f_limit_applicable": False,
        "distance_covariance_rank": None,
        "distance_covariance_condition": None,
        "distance_regularized_inverse": None,
        "n_residual_flags": None,
        "n_leverage_flags": None,
        "n_t2_flags": None,
    }

    def package(mask, summary, residuals, distances, squared):
        status["n_combined_flags"] = int(np.sum(mask))
        if return_status:
            return mask, summary, residuals, distances, squared, status
        return mask, summary, residuals, distances, squared

    if n < 5:
        status.update(
            {
                "status": "insufficient_observations",
                "error": "At least five observations are required for diagnostics.",
            }
        )
        return package(
            np.zeros(n, dtype=bool),
            "Diagnostics unavailable: at least five observations are required.",
            None,
            None,
            None,
        )
    if len(y_pred) != n or len(X) != n:
        raise ValueError("Diagnostic y_true, y_pred, and X row counts must match.")
    if not np.all(np.isfinite(y_true)) or not np.all(np.isfinite(y_pred)):
        raise ValueError("Diagnostics require finite observed and predicted responses.")
    resid = y_true - y_pred
    res_out = np.abs(_robust_mad_z(resid)) > residual_z
    status["n_residual_flags"] = int(np.sum(res_out))
    try:
        lev_d, t2, distance_status = _mahalanobis_distances(
            X, X_reference=X_reference, return_status=True
        )
        lev_out = _robust_mad_z(lev_d) > 3.0
        status["n_leverage_flags"] = int(np.sum(lev_out))
        p = X.shape[1]
        n_ref = len(X) if X_reference is None else len(X_reference)
        status.update(
            {
                "distance_covariance_rank": distance_status["covariance_rank"],
                "distance_covariance_condition": distance_status[
                    "covariance_condition"
                ],
                "distance_regularized_inverse": distance_status[
                    "regularized_inverse"
                ],
                "f_limit_applicable": bool(
                    distance_status["f_limit_applicable"] and groups is None
                ),
            }
        )
        if t2_threshold is not None:
            limit = float(t2_threshold)
            status["limit_basis"] = "user_supplied_threshold"
        elif (
            X_reference is not None
            and groups is None
            and distance_status["f_limit_applicable"]
        ):
            limit = mahalanobis_observation_limit(n_ref, p)
            status["limit_basis"] = "classical_new_observation_F_limit"
        else:
            limit = float("nan")
            status["limit_basis"] = (
                "robust_upper_tail_grouped_dependence_no_F_limit"
                if groups is not None
                else "robust_upper_tail_no_valid_F_limit"
            )
        if np.isfinite(limit):
            t2_out = t2 > limit
        else:
            t2_out = _robust_mad_z(t2) > 3.0
        status["n_t2_flags"] = int(np.sum(t2_out))
        summary = (
            f"{int(np.sum(res_out | lev_out | t2_out))} potential outliers "
            f"(residual or upper-tail distance diagnostics; {status['limit_basis']})"
        )
    except (
        ValueError,
        TypeError,
        IndexError,
        ZeroDivisionError,
        np.linalg.LinAlgError,
        FloatingPointError,
    ) as exc:
        lev_d = np.full(n, np.nan)
        t2 = np.full(n, np.nan)
        lev_out = np.zeros(n, dtype=bool)
        t2_out = np.zeros(n, dtype=bool)
        status.update({"status": "residual_only_distance_failed", "error": str(exc)})
        summary = (
            f"{int(np.sum(res_out))} residual flags; distance diagnostics unavailable: {exc}"
        )
    combined = res_out | lev_out | t2_out
    return package(combined, summary, resid, lev_d, t2)


def calculate_vip(pls_model, X):
    """VIP using sklearn PLSRegression's (n_targets, n_components) loadings shape."""
    t = np.asarray(pls_model.x_scores_, dtype=float)
    w = np.asarray(pls_model.x_weights_, dtype=float)
    q = np.asarray(pls_model.y_loadings_, dtype=float)
    if t.ndim != 2 or w.ndim != 2:
        raise ValueError("Invalid PLS score/weight dimensions for VIP.")
    p = X.shape[1]
    n_comp = t.shape[1]
    if w.shape[0] != p or w.shape[1] < n_comp:
        raise ValueError("PLS weight matrix does not match X/features.")
    if q.ndim == 2:
        if q.shape[1] == n_comp:  # sklearn: (n_targets, n_components)
            q2 = np.sum(q**2, axis=0)
        elif q.shape[0] == n_comp:  # defensive support for transposed layouts
            q2 = np.sum(q**2, axis=1)
        else:
            raise ValueError(
                f"Cannot align y_loadings shape {q.shape} with {n_comp} components."
            )
    elif q.ndim == 1 and len(q) == n_comp:
        q2 = q**2
    else:
        raise ValueError(f"Invalid y_loadings shape {q.shape}.")
    ss = np.sum(t**2, axis=0) * q2
    total_ss = float(np.sum(ss))
    if not np.isfinite(total_ss) or total_ss <= 0:
        raise ValueError(
            "VIP is undefined because component y-variance weights sum to zero."
        )
    vip = np.zeros(p, dtype=float)
    for j in range(p):
        vip[j] = np.sqrt(p * np.sum((w[j, :n_comp] ** 2) * ss) / total_ss)
    return vip


def select_features_by_vip(X, y, max_features=50, vip_threshold=1.0, n_components=5):
    """Select features by VIP threshold/cap and return (mask, VIP scores)."""
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=float).ravel()
    n_samples, n_features = X.shape
    if n_features <= 1 or n_samples < 5:
        return np.ones(n_features, dtype=bool), np.ones(n_features, dtype=float)
    nc = max(1, min(n_components, n_samples - 2, n_features))
    sc = StandardScaler()
    Xs = sc.fit_transform(X)
    pls = SafePLSRegression(max_components=nc).fit(Xs, y)
    vip = calculate_vip(pls.pls, Xs)
    selected = vip >= vip_threshold
    if selected.sum() == 0:
        top = np.argsort(vip)[-min(max_features, n_features) :]
        selected = np.zeros(n_features, dtype=bool)
        selected[top] = True
    elif selected.sum() > max_features:
        top = np.argsort(vip)[-max_features:]
        selected = np.zeros(n_features, dtype=bool)
        selected[top] = True
    return selected, vip


def select_features_by_correlation(X, y, max_features=50, abs_corr_threshold=0.3):
    """Select features with highest absolute correlation to y."""
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=float).ravel()
    n_features = X.shape[1]
    if n_features <= 1:
        return np.ones(n_features, dtype=bool), np.zeros(n_features)

    corrs = np.zeros(n_features)
    for j in range(n_features):
        if np.std(X[:, j]) == 0 or np.std(y) == 0:
            corrs[j] = 0.0
        else:
            c = np.corrcoef(X[:, j], y)[0, 1]
            corrs[j] = 0.0 if not np.isfinite(c) else abs(c)

    selected = corrs >= abs_corr_threshold
    if selected.sum() == 0 or selected.sum() > max_features:
        top = np.argsort(corrs)[-min(max_features, n_features) :]
        selected = np.zeros(n_features, dtype=bool)
        selected[top] = True
    return selected, corrs


def _interval_mask_cv_score(mask, X, y, n_splits, n_components, groups):
    if mask.sum() < 2:
        return -np.inf, True
    X_sub = X[:, mask]
    y_hat = np.zeros_like(y, dtype=float)
    try:
        for tr_idx, va_idx in _cv_splits(X_sub, y, n_splits, 42, groups):
            _check_cancel()
            scaler = StandardScaler()
            Xtr = scaler.fit_transform(X_sub[tr_idx])
            Xva = scaler.transform(X_sub[va_idx])
            nc = max(1, min(n_components, len(tr_idx) - 1, X_sub.shape[1]))
            model = SafePLSRegression(max_components=nc).fit(Xtr, y[tr_idx])
            y_hat[va_idx] = model.predict(Xva)
        return (float(r2_score(y, y_hat)) if np.std(y) > 0 else -np.inf), False
    except _RunCancelled:
        raise
    except (ValueError, TypeError, IndexError, ZeroDivisionError, np.linalg.LinAlgError, FloatingPointError):
        return -np.inf, True


def _best_interval_candidate(intervals, selected, best_score, score_function):
    first_round = not np.isfinite(best_score)
    best_gain = round_best_score = -np.inf
    best_interval = None
    for start, end in intervals:
        if selected[start:end].all():
            continue
        trial = selected.copy()
        trial[start:end] = True
        score = score_function(trial)
        if not np.isfinite(score):
            continue
        gain = score - best_score if not first_round else 0.0
        better = score > round_best_score if first_round else np.isfinite(gain) and gain > best_gain
        if better:
            round_best_score = score
            best_gain = gain
            best_interval = (start, end, score)
    return first_round, best_gain, best_interval


def select_features_interval(
    X,
    y,
    interval_width=10,
    max_intervals=8,
    n_components=3,
    return_diagnostics=False,
    groups=None,
):
    """Forward interval PLS with diagnostics and no total-failure all-True fallback."""
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=float).ravel()
    n_samples, n_features = X.shape
    if n_features <= interval_width or n_samples < 8:
        diag = {
            "applied": False,
            "reason": "Insufficient predictors or samples for interval selection",
            "candidates_scored": 0,
            "candidates_failed": 0,
        }
        base = (np.ones(n_features, dtype=bool), None)
        return (*base, diag) if return_diagnostics else base
    n_splits = min(3, max(2, n_samples // 6))
    step = max(1, interval_width // 2)
    intervals = [
        (st, st + interval_width)
        for st in range(0, n_features - interval_width + 1, step)
    ]
    # The stepped grid need not end at the final predictor. Always add the
    # terminal full-width interval so every predictor is eligible for selection.
    terminal = (n_features - interval_width, n_features)
    if terminal not in intervals:
        intervals.append(terminal)
    intervals = sorted(set(intervals))
    candidates_scored = candidates_failed = 0

    def _cv_score(mask):
        nonlocal candidates_scored, candidates_failed
        candidates_scored += 1
        score, failed = _interval_mask_cv_score(mask, X, y, n_splits, n_components, groups)
        candidates_failed += int(failed)
        return score

    selected = np.zeros(n_features, dtype=bool)
    history = []
    best_score = -np.inf
    stopped_reason = "maximum_intervals_reached"
    for interval_step in range(max_intervals):
        _check_cancel()
        _notify_stage(f"Interval selection round {interval_step + 1}/{max_intervals}")
        first_round, best_gain, best_interval = _best_interval_candidate(
            intervals, selected, best_score, _cv_score
        )
        if best_interval is None:
            stopped_reason = "no_finite_candidate"
            break
        if not first_round and best_gain <= 1e-4:
            stopped_reason = "minimum_positive_gain_not_met"
            break
        start, end, score = best_interval
        selected[start:end] = True
        best_score = score
        history.append((score, start, end))
    if selected.sum() == 0:
        raise RuntimeError(
            "Interval feature selection failed: no finite CV candidate was available."
        )
    diag = {
        "applied": True,
        "candidates_scored": candidates_scored,
        "candidates_failed": candidates_failed,
        "candidates_valid": candidates_scored - candidates_failed,
        "intervals_added": len(history),
        "interval_width": interval_width,
        "candidate_intervals_zero_based_half_open": [list(x) for x in intervals],
        "candidate_coverage_complete": bool(
            set().union(*(set(range(st, en)) for st, en in intervals))
            == set(range(n_features))
        ),
        "first_round_policy": (
            "Highest finite single-candidate CV score; a negative best score is "
            "accepted explicitly as the best available predictive fallback."
        ),
        "stopped_reason": stopped_reason,
        "final_cv_score": float(best_score),
    }
    return (selected, history, diag) if return_diagnostics else (selected, history)


class TargetScaledRegressor:
    """Training-only target scaler wrapper; predictions and linear equations are in original y units."""

    def __init__(self, estimator):
        self.estimator = estimator

    def fit(self, X, y):
        y = np.asarray(y, dtype=float).ravel()
        self.y_mean_ = float(np.mean(y))
        sd = float(np.std(y, ddof=0))
        self.y_scale_ = sd if sd > 0 else 1.0
        self.estimator.fit(X, (y - self.y_mean_) / self.y_scale_)
        if hasattr(self.estimator, "coef_"):
            self.coef_ = (
                np.asarray(self.estimator.coef_, dtype=float).ravel() * self.y_scale_
            )
            self.intercept_ = (
                float(np.asarray(self.estimator.intercept_).ravel()[0]) * self.y_scale_
                + self.y_mean_
            )
        return self

    def predict(self, X):
        return (
            np.asarray(self.estimator.predict(X), dtype=float).ravel() * self.y_scale_
            + self.y_mean_
        )


def _optimized_model_provenance(name, model):
    """Expose final optimized state without confusing it with CV initial values."""
    estimator = getattr(model, "estimator", model)
    if name == "Gaussian Process (GPR)" and isinstance(estimator, GaussianProcessRegressor):
        kernel = getattr(estimator, "kernel_", None)
        constant_kernel = getattr(kernel, "k1", None)
        rbf_kernel = getattr(kernel, "k2", None)
        constant = getattr(constant_kernel, "constant_value", None)
        length = getattr(rbf_kernel, "length_scale", None)
        theta = np.asarray(getattr(kernel, "theta", []), dtype=float).ravel()
        return {
            "parameter_role": "final_optimizer_state_after_CV_selected_initial_kernel",
            "fitted_kernel": str(kernel),
            "optimized_constant_amplitude": float(constant) if constant is not None else None,
            "optimized_rbf_length_scale": float(length) if length is not None else None,
            "optimizer": str(getattr(estimator, "optimizer", "")),
            "n_restarts_optimizer": int(getattr(estimator, "n_restarts_optimizer", 0)),
            "theta": theta.tolist(),
        }
    if name == "MLP / ANN" and isinstance(estimator, MLPRegressor):
        n_iter = int(getattr(estimator, "n_iter_", 0))
        max_iter = int(getattr(estimator, "max_iter", 0))
        return {
            "n_iter": n_iter,
            "max_iter": max_iter,
            "iteration_budget_reached": bool(n_iter >= max_iter),
            "final_training_loss": float(getattr(estimator, "loss_", np.nan)),
            "interpretation": "Iteration count/loss describe optimization, not predictive validation.",
        }
    return {}


def evaluate_nested_q2(
    model_name,
    X_raw,
    y,
    ui,
    seed=42,
    cv_folds=None,
    feature_names_all=None,
    selection_cache=None,
    groups=None,
    provenance=None,
):
    """Out-of-fold Q² with optional requested/actual fold and tuning provenance."""
    _check_cancel()
    y = np.asarray(y, dtype=float).ravel()
    X_raw = np.asarray(X_raw, dtype=float)
    requested = int(cv_folds or (3 if ui.get("is_fast") else 5))
    details = {
        "requested_outer_folds": requested,
        "actual_outer_folds": 0,
        "status": "not_calculated",
        "outer_folds": [],
    }

    def finish(value):
        if provenance is not None:
            provenance.clear()
            provenance.update(details)
        return value

    if len(y) < 4 or np.std(y) == 0:
        details["status"] = "undefined_insufficient_samples_or_constant_response"
        return finish(float("nan"))
    splits = _cv_splits(X_raw, y, requested, seed, groups)
    details["actual_outer_folds"] = len(splits)
    if len(splits) < 2:
        details["status"] = "undefined_fewer_than_two_folds"
        return finish(float("nan"))
    y_hat = np.full_like(y, np.nan, dtype=float)
    group_arr = None if groups is None else np.asarray(groups, dtype=object).ravel()
    for fold_no, (tr, va) in enumerate(splits, start=1):
        _check_cancel()
        _notify_stage(f"Outer Q² fold {fold_no}/{len(splits)} ({model_name})")
        fold_groups = None if group_arr is None else group_arr[tr]
        fitted = fit_model_pipeline(
            model_name,
            X_raw[tr],
            y[tr],
            X_raw[va],
            ui,
            seed + fold_no * 37,
            feature_names_all=feature_names_all,
            selection_cache=selection_cache,
            groups_train=fold_groups,
        )
        y_hat[va] = fitted["y_hat_eval"]
        details["outer_folds"].append(
            {
                "fold": fold_no,
                "seed": int(seed + fold_no * 37),
                "n_train": int(len(tr)),
                "n_validation": int(len(va)),
                "train_local_indices": np.asarray(tr, dtype=int).tolist(),
                "validation_local_indices": np.asarray(va, dtype=int).tolist(),
                "inner_tuning": fitted.get("tuning_provenance", {}),
                "chosen_alpha": fitted.get("chosen_alpha"),
                "chosen_n_components": fitted.get("chosen_n_components"),
                "actual_fitted_n_components": fitted.get("actual_fitted_n_components"),
                "chosen_tree": fitted.get("chosen_tree"),
                "selected_feature_names": [str(v) for v in fitted.get("feature_names", [])],
                "n_selected_features": int(len(fitted.get("feature_names", []))),
                "feature_selection_status": fitted.get("selection", {}).get("status"),
                "feature_selection_applied": fitted.get("selection", {}).get("applied"),
                "optimized_model_provenance": fitted.get("optimized_model_provenance", {}),
            }
        )
    value = float(r2_score(y, y_hat))
    details["status"] = "complete" if np.isfinite(value) else "undefined_nonfinite_q2"
    details["all_rows_predicted_exactly_once"] = bool(np.all(np.isfinite(y_hat)))
    return finish(value)


def _tree_tuning_grid(model_name, n, full):
    if full:
        if "Gradient" in model_name:
            return [2, 3, 4, 5], [1, 2, 3, 5], [50, 100], (3, 3, 100)
        depths = [3, 4, 6, 8, 10] if n >= 60 else [3, 4, 6]
        return depths, [1, 2, 3, 5], [50, 100], (6, 3, 100)
    if "Gradient" in model_name:
        return [2, 3], [2, 3], [50], (3, 3, 50)
    depths = [4, 6] if n >= 40 else [3, 4]
    return depths, [2, 3], [50], (4, 3, 50)


def _make_tree_candidate(model_name, depth, leaf, n_estimators):
    cls = (
        RandomForestRegressor if "Random Forest" in model_name
        else ExtraTreesRegressor if "Extra Trees" in model_name
        else GradientBoostingRegressor
    )
    return cls(n_estimators=n_estimators, max_depth=depth, min_samples_leaf=leaf, random_state=42)


def _select_tree_params_light(
    model_name, X, y, seed=42, full=False, groups=None, return_details=False,
    fold_preprocessor=None,
):
    """Tree tuning with explicit holdout/default provenance and no tiny-n resubstitution."""
    n = len(y)
    depths, leaves, n_ests, default = _tree_tuning_grid(model_name, n, full)

    candidates = [
        (d, leaf, ne)
        for d in depths
        for leaf in leaves
        for ne in n_ests
        if leaf < max(2, n // 3)
    ]
    design = "group_disjoint_holdout" if groups is not None else "row_holdout"
    details = {
        "design": design,
        "performed": False,
        "seed": int(seed),
        "training_n": int(n),
        "candidate_count": int(len(candidates)),
        "candidates_failed": 0,
        "candidates_valid": 0,
        "best_holdout_r2": None,
        "default_used": True,
        "reason": "",
    }

    def finish(params):
        details["selected_depth_leaf_estimators"] = list(params)
        return (params, details) if return_details else params

    if n < 10:
        details.update(
            design="default_tiny_n_no_tuning",
            reason="Fewer than 10 training rows: tuning disabled; no resubstitution or holdout claim.",
        )
        return finish(default)
    if not candidates:
        details["reason"] = "No candidate satisfied the leaf-size rule; documented default used."
        return finish(default)

    best_params = default
    best_q = -np.inf
    Xs = np.asarray(X, dtype=float)
    tr, va = _holdout_split(Xs, y, test_size=0.3, seed=seed, groups=groups)
    details.update(
        performed=True,
        n_tuning_train=int(len(tr)),
        n_tuning_validation=int(len(va)),
        tuning_membership_sha256=_split_digest(tr, va),
    )
    if fold_preprocessor is None:
        X_tuning_train, X_tuning_validation = Xs[tr], Xs[va]
    else:
        X_tuning_train, X_tuning_validation = fold_preprocessor(tr, va)
    details["feature_selection_nested_in_tuning_training_split"] = fold_preprocessor is not None
    for d, leaf, ne in candidates:
        _check_cancel()
        try:
            mdl = _make_tree_candidate(model_name, d, leaf, ne)
            mdl.fit(X_tuning_train, y[tr])
            pred = mdl.predict(X_tuning_validation)
            q = r2_score(y[va], pred) if len(va) > 1 and np.std(y[va]) > 0 else -np.inf
            if not np.isfinite(q):
                raise ValueError("Undefined tree-holdout R²")
            details["candidates_valid"] += 1
            if q > best_q:
                best_q = q
                best_params = (d, leaf, ne)
        except _RunCancelled:
            raise
        except (
            ValueError,
            TypeError,
            FloatingPointError,
            ZeroDivisionError,
            np.linalg.LinAlgError,
        ):
            details["candidates_failed"] += 1
    _check_cancel()
    if np.isfinite(best_q):
        details.update(
            best_holdout_r2=float(best_q),
            default_used=False,
            reason="Best finite training-only holdout R² selected.",
        )
    else:
        details["reason"] = "No valid finite holdout candidate; documented default used."
    return finish(best_params)


def _tree_candidate_repeated_cv_score(
    model_name, params, repeated_folds, y, n_repeats
):
    """Return mean pooled-OOF R² across repeats and explicit per-repeat scores."""
    repeat_scores = []
    for folds in repeated_folds:
        y_hat = np.full_like(np.asarray(y, dtype=float), np.nan, dtype=float)
        for va_idx, Xtr, Xva, ytr in folds:
            _check_cancel()
            model = _make_tree_candidate(model_name, *params)
            model.fit(Xtr, ytr)
            y_hat[va_idx] = np.asarray(model.predict(Xva), dtype=float).ravel()
        if not np.all(np.isfinite(y_hat)) or np.std(y) <= 0:
            raise ValueError("Tree candidate produced undefined repeated-CV predictions.")
        score = float(r2_score(y, y_hat))
        if not np.isfinite(score):
            raise ValueError("Tree candidate produced a nonfinite repeat R².")
        repeat_scores.append(score)
    if len(repeat_scores) != int(n_repeats):
        raise ValueError("Not every requested tree-tuning repeat was evaluated.")
    return float(np.mean(repeat_scores)), repeat_scores


def _select_tree_params_repeated_cv(
    model_name, X, y, seed=42, full=False, groups=None, n_splits=3,
    n_repeats=2, fold_preprocessor=None,
):
    """Full-mode tree tuning by repeated inner CV with nested preprocessing."""
    n = len(y)
    depths, leaves, n_ests, default = _tree_tuning_grid(model_name, n, full)
    candidates = [
        (depth, leaf, estimators)
        for depth in depths for leaf in leaves for estimators in n_ests
        if leaf < max(2, n // 3)
    ]
    details = {
        "design": "repeated_group_disjoint_cv" if groups is not None else "repeated_row_cv",
        "performed": False, "seed": int(seed), "training_n": int(n),
        "n_repeats": int(n_repeats), "requested_inner_folds": int(n_splits),
        "candidate_count": len(candidates), "candidates_failed": 0,
        "candidates_valid": 0, "candidate_records": [],
        "default_used": True, "reason": "",
        "feature_selection_nested_in_tuning_training_split": fold_preprocessor is not None,
    }

    def finish(params):
        details["selected_depth_leaf_estimators"] = list(params)
        return params, details

    if n < 10:
        details.update(
            design="default_tiny_n_no_tuning",
            reason="Fewer than 10 training rows: tuning disabled; no resubstitution or holdout claim.",
        )
        return finish(default)
    if not candidates:
        details["reason"] = "No candidate satisfied the leaf-size rule; documented default used."
        return finish(default)

    Xs = np.asarray(X, dtype=float)
    repeated_folds, repeat_memberships, actual_folds = [], [], []
    for repeat in range(int(n_repeats)):
        repeat_seed = int(seed) + 1009 * repeat
        splits = _cv_splits(Xs, y, n_splits, repeat_seed, groups)
        if len(splits) < 2:
            details["reason"] = "Fewer than two valid inner folds; documented default used."
            return finish(default)
        actual_folds.append(len(splits))
        repeat_memberships.append({
            "repeat": repeat,
            "seed": repeat_seed,
            "membership_sha256": _json_provenance_digest([
                [np.asarray(tr, dtype=int).tolist(), np.asarray(va, dtype=int).tolist()]
                for tr, va in splits
            ]),
        })
        repeated_folds.append(_prepare_tuning_folds(splits, Xs, y, fold_preprocessor))

    details.update(
        performed=True, actual_inner_folds_by_repeat=actual_folds,
        repeat_memberships=repeat_memberships,
    )
    best_params, best_score = default, -np.inf
    for candidate_index, params in enumerate(candidates):
        _check_cancel()
        record = {
            "candidate_index": candidate_index, "candidate": list(params),
            "status": "failed", "score": None, "repeat_scores": [], "error": "",
        }
        try:
            score, repeat_scores = _tree_candidate_repeated_cv_score(
                model_name, params, repeated_folds, y, n_repeats
            )
            record.update(status="valid", score=score, repeat_scores=repeat_scores)
            details["candidates_valid"] += 1
            if score > best_score:
                best_score, best_params = score, params
        except _RunCancelled:
            raise
        except (ValueError, TypeError, IndexError, ZeroDivisionError,
                np.linalg.LinAlgError, FloatingPointError) as exc:
            details["candidates_failed"] += 1
            record["error"] = str(exc)
        details["candidate_records"].append(record)
        _notify_stage(
            f"Repeated inner tree tuning: {candidate_index + 1}/{len(candidates)} candidates"
        )

    if np.isfinite(best_score):
        details.update(
            best_mean_repeated_cv_r2=float(best_score), default_used=False,
            reason="Maximum mean pooled out-of-fold R² across fully preprocessed repeated inner CV.",
        )
    else:
        details["reason"] = "No valid finite repeated-CV candidate; documented default used."
    return finish(best_params)


def _prepare_tuning_folds(splits, X, y, fold_preprocessor):
    folds = []
    for tr_idx, va_idx in splits:
        if fold_preprocessor is None:
            scaler = StandardScaler()
            Xtr, Xva = scaler.fit_transform(X[tr_idx]), scaler.transform(X[va_idx])
        else:
            Xtr, Xva = fold_preprocessor(tr_idx, va_idx)
        folds.append((va_idx, Xtr, Xva, y[tr_idx]))
    return folds


def _cv_grid_search(
    build, values, X, y, seed=42, cv_folds=None, groups=None, provenance=None,
    fold_preprocessor=None,
):
    """Finite-only grid search with fully nested per-fold preprocessing/selection."""
    _check_cancel()
    n = len(y)
    values = list(values)
    details = {
        "performed": False,
        "candidate_count": len(values),
        "candidates_valid": 0,
        "candidates_failed": 0,
        "candidate_records": [],
        "selected_value": None,
        "best_score": None,
        "selection_reason": "",
        "feature_selection_nested_in_inner_folds": fold_preprocessor is not None,
    }

    def finish(result):
        details["candidate_records"] = sorted(
            details["candidate_records"], key=lambda row: row["candidate_index"]
        )
        if provenance is not None:
            provenance.update(details)
        return result

    if n < 4 or not values:
        details["selection_reason"] = "Insufficient rows or no candidates; grid search not performed."
        return finish(None)
    n_splits = cv_folds or min(3, max(2, n // 5))
    splits = _cv_splits(X, y, n_splits, seed, groups)
    if len(splits) < 2:
        details["selection_reason"] = "Fewer than two valid inner folds; grid search not performed."
        return finish(None)
    details["performed"] = True
    folds = _prepare_tuning_folds(splits, X, y, fold_preprocessor)
    done_count = 0
    lock = threading.Lock()

    def _eval_value(indexed_value):
        candidate_index, v = indexed_value
        _check_cancel()
        record = {
            "candidate_index": int(candidate_index),
            "candidate": v,
            "status": "failed",
            "score": None,
            "error": "",
        }
        try:
            y_hat = np.full_like(y, np.nan, dtype=float)
            for va_idx, Xtr_s, Xva_s, y_tr in folds:
                _check_cancel()
                mdl = build(v)
                mdl.fit(Xtr_s, y_tr)
                y_hat[va_idx] = np.asarray(mdl.predict(Xva_s)).ravel()
            if not np.all(np.isfinite(y_hat)):
                raise ValueError("Candidate produced nonfinite out-of-fold predictions.")
            q2 = float(r2_score(y, y_hat)) if np.std(y) > 0 else -np.inf
            if not np.isfinite(q2):
                raise ValueError("Candidate produced an undefined inner-CV score.")
            record.update(status="valid", score=q2)
            result = (v, q2)
        except _RunCancelled:
            raise
        except (
            ValueError,
            TypeError,
            IndexError,
            ZeroDivisionError,
            np.linalg.LinAlgError,
            FloatingPointError,
        ) as exc:
            record["error"] = str(exc)
            result = None
        nonlocal done_count
        with lock:
            done_count += 1
            current = done_count
            details["candidate_records"].append(record)
            if record["status"] == "valid":
                details["candidates_valid"] += 1
            else:
                details["candidates_failed"] += 1
        _notify_stage(
            f"Inner hyperparameter tuning: {current}/{len(values)} candidates"
        )
        return record, result

    try:
        from joblib import Parallel, delayed
    except ImportError:
        Parallel = delayed = None
    results = None
    if Parallel is not None:
        try:
            results = Parallel(n_jobs=-1, prefer="threads")(
                delayed(_eval_value)(item) for item in enumerate(values)
            )
        except _RunCancelled:
            raise
        except RuntimeError as exc:
            # Only unexpected runtime/backend failures trigger sequential retry.
            warnings.warn(
                f"Parallel tuning backend failed; retrying sequentially: {exc}",
                RuntimeWarning,
            )
            details["candidate_records"] = []
            details["candidates_valid"] = details["candidates_failed"] = 0
            done_count = 0
    if results is None:
        results = [_eval_value(item) for item in enumerate(values)]
    details["candidate_records"] = [record for record, _ in results]
    details["candidates_valid"] = sum(
        record["status"] == "valid" for record, _ in results
    )
    details["candidates_failed"] = len(results) - details["candidates_valid"]
    valid = [result for _, result in results if result is not None and np.isfinite(result[1])]
    if not valid:
        details["selection_reason"] = "No candidate produced a finite inner-CV score."
        return finish(None)
    best_value, best_score = max(valid, key=lambda item: item[1])
    details.update(
        selected_value=best_value,
        best_score=float(best_score),
        selection_reason="Maximum finite pooled out-of-fold inner-CV R2.",
    )
    return finish((best_value, float(best_score)))


def _f_pls(a, nc, tree):
    return SafePLSRegression(max_components=nc if nc is not None else 5)


def _f_pcr(a, nc, tree):
    return PipelinePCARegression(max_components=nc if nc is not None else 5)


def _f_ridge(a, nc, tree):
    return Ridge(alpha=a if a is not None else 1.0)


def _f_lasso(a, nc, tree):
    return Lasso(alpha=a if a is not None else 0.01, max_iter=10000)


def _f_elastic(a, nc, tree):
    return ElasticNet(alpha=a if a is not None else 0.01, l1_ratio=0.5, max_iter=10000)


def _f_svr(a, nc, tree):
    return SVR(kernel="rbf", C=a if a is not None else 10.0, epsilon=0.05)


def _f_rf(a, nc, tree):
    d, leaf, ne = tree if tree is not None else (6, 3, 100)
    return RandomForestRegressor(
        n_estimators=ne, max_depth=d, min_samples_leaf=leaf, random_state=42
    )


def _f_et(a, nc, tree):
    d, leaf, ne = tree if tree is not None else (6, 3, 100)
    return ExtraTreesRegressor(
        n_estimators=ne, max_depth=d, min_samples_leaf=leaf, random_state=42
    )


def _f_gb(a, nc, tree):
    d, leaf, ne = tree if tree is not None else (3, 3, 100)
    return GradientBoostingRegressor(
        n_estimators=ne, max_depth=d, min_samples_leaf=leaf, random_state=42
    )


def _f_gpr(a, nc, tree):
    length = a if a is not None else 1.0
    kernel = ConstantKernel(1.0, (1e-3, 1e3)) * RBF(length, (1e-2, 1e2))
    return GaussianProcessRegressor(kernel=kernel, alpha=1e-5, random_state=42)


def _f_knn(a, nc, tree):
    return KNeighborsRegressor(n_neighbors=nc if nc is not None else 5)


def _f_mlp(a, nc, tree):
    return MLPRegressor(
        hidden_layer_sizes=(30, 15),
        max_iter=_MLP_MAX_ITER,
        alpha=a if a is not None else 0.01,
        random_state=42,
    )


def _f_ols(a, nc, tree):
    return LinearRegression()


def _f_stepwise(a, nc, tree):
    return LinearRegression()


FACTORY_BUILDERS = {
    "pls": _f_pls,
    "pcr": _f_pcr,
    "ridge": _f_ridge,
    "lasso": _f_lasso,
    "elastic": _f_elastic,
    "svr": _f_svr,
    "rf": _f_rf,
    "et": _f_et,
    "gb": _f_gb,
    "gpr": _f_gpr,
    "knn": _f_knn,
    "mlp": _f_mlp,
    "ols": _f_ols,
    "stepwise": _f_stepwise,
}


def _make_model(name, alpha=None, n_components=None, tree=None):
    """Registry-factory estimator creation with optional target scaling."""
    estimator = FACTORY_BUILDERS[MODEL_REGISTRY[name]["factory"]](
        alpha, n_components, tree
    )
    if MODEL_REGISTRY.get(name, {}).get("target_scaling", False):
        return TargetScaledRegressor(estimator)
    return estimator


def cluster_interval_reliability(n_groups):
    """Return explicit precision metadata without suppressing requested intervals."""
    if n_groups is None:
        return {
            "interval_precision": "row_pair_bootstrap_not_cluster_based",
            "small_cluster_warning": "",
        }
    n_groups = int(n_groups)
    if n_groups < 10:
        return {
            "interval_precision": "very_coarse_fewer_than_10_groups",
            "small_cluster_warning": (
                f"Only {n_groups} validation groups are available. This fixed-prediction "
                "cluster-bootstrap interval is very coarse and exploratory; it is not a "
                "confirmatory population interval. Collect more independent groups."
            ),
        }
    if n_groups < 20:
        return {
            "interval_precision": "low_precision_10_to_19_groups",
            "small_cluster_warning": (
                f"Only {n_groups} validation groups are available. The cluster-bootstrap "
                "interval remains low-precision and exploratory."
            ),
        }
    return {
        "interval_precision": "exploratory_20_or_more_groups",
        "small_cluster_warning": (
            "At least 20 groups were resampled, but the fixed-prediction interval remains "
            "exploratory and excludes fitting and model-selection uncertainty."
        ),
    }


def _bootstrap_replicate_metrics(y, p, rng, group_indices):
    n = len(y)
    if group_indices is None:
        idx = rng.randint(0, n, size=n)
    else:
        chosen = rng.randint(0, len(group_indices), size=len(group_indices))
        idx = np.concatenate([group_indices[g] for g in chosen])
    current = fixed_prediction_metrics(y[idx], p[idx])
    return {("rmse" if key == "rmsep" else key): value for key, value in current.items() if key in {"r2", "rmsep", "ccc", "rpd"}}


def _bootstrap_metric_summary(values, n_boot):
    out = {}
    for key, vals in values.items():
        out[key + "_low"] = float(np.percentile(vals, 2.5)) if vals else float("nan")
        out[key + "_high"] = float(np.percentile(vals, 97.5)) if vals else float("nan")
    return out


def bootstrap_external_intervals(y_true, y_pred, n_boot=2000, seed=42, groups=None):
    """Fixed-prediction row-pair or whole-cluster percentile bootstrap.

    Complete groups are resampled when supplied. Every replicate uses the same
    canonical metrics as the command-line tools; no model is refitted.
    """
    y_t = np.asarray(y_true, dtype=float).ravel()
    y_p = np.asarray(y_pred, dtype=float).ravel()
    if len(y_t) != len(y_p) or len(y_t) < 2:
        raise ValueError("Bootstrap requires matching vectors with n >= 2")
    if not np.all(np.isfinite(y_t)) or not np.all(np.isfinite(y_p)):
        raise ValueError("Bootstrap requires finite targets and predictions.")
    n_boot = int(n_boot)
    if n_boot < 1:
        raise ValueError("n_boot must be >= 1")
    rng = np.random.RandomState(seed)
    n = len(y_t)
    codes = _group_codes(groups, n) if groups is not None else None
    group_indices = (
        [np.flatnonzero(codes == code) for code in np.unique(codes)]
        if codes is not None else None
    )
    values = {key: [] for key in ("r2", "rmse", "ccc", "rpd")}
    for _ in range(n_boot):
        current = _bootstrap_replicate_metrics(y_t, y_p, rng, group_indices)
        for key in values:
            value = current[key]
            if np.isfinite(value):
                values[key].append(float(value))
    out = {
        "n": n,
        "n_boot": n_boot,
        "method": "fixed_prediction_whole_cluster_bootstrap" if codes is not None else "fixed_prediction_row_pair_bootstrap",
        "n_groups": None if codes is None else int(len(np.unique(codes))),
        "excluded_constant_r2": int(n_boot - len(values["r2"])),
        "excluded_undefined_ccc": int(n_boot - len(values["ccc"])),
        "excluded_undefined_rpd": int(n_boot - len(values["rpd"])),
    }
    out.update(cluster_interval_reliability(out["n_groups"]))
    out.update(_bootstrap_metric_summary(values, n_boot))
    return out

def fixed_prediction_metrics(y_true, y_pred):
    """Canonical fixed-prediction metrics shared by application and CLI tools."""
    y = np.asarray(y_true, dtype=float).ravel()
    p = np.asarray(y_pred, dtype=float).ravel()
    if len(y) != len(p) or len(y) < 1:
        raise ValueError("Fixed-prediction metrics require matching nonempty vectors.")
    if not np.all(np.isfinite(y)) or not np.all(np.isfinite(p)):
        raise ValueError("Fixed-prediction metrics require finite values.")
    residual = y - p
    ss_res = float(np.sum(residual ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    rmse = float(np.sqrt(ss_res / len(y)))
    return {
        "r2": float(1.0 - ss_res / ss_tot) if ss_tot > 0 else float("nan"),
        "rmsep": rmse,
        "mae": float(np.mean(np.abs(residual))),
        "bias_actual_minus_predicted": float(np.mean(residual)),
        "ccc": float(concordance_correlation_coefficient(y, p)),
        "rpd": float(calculate_rpd(y, rmse)),
    }


def build_calibration_domain(X_raw, feature_names):
    """Store training-only raw-feature ranges; never derive them from new data."""
    X = np.asarray(X_raw, dtype=float)
    names = [str(v) for v in feature_names]
    if X.ndim != 2 or X.shape[1] != len(names) or len(X) < 1:
        raise ValueError("Calibration domain requires aligned nonempty raw features.")
    if not np.all(np.isfinite(X)):
        raise ValueError("Calibration domain requires finite raw features.")
    return {
        "schema": "RAP_CALIBRATION_DOMAIN_1",
        "method": "training_only_raw_feature_min_max",
        "warning_scope": "Range flags diagnose extrapolation; they do not prove validity or invalidity.",
        "features": [
            {
                "name": name,
                "min": float(np.min(X[:, j])),
                "max": float(np.max(X[:, j])),
                "mean": float(np.mean(X[:, j])),
                "sd_population": float(np.std(X[:, j], ddof=0)),
                "n_training": int(len(X)),
            }
            for j, name in enumerate(names)
        ],
    }


def prediction_domain_diagnostics(domain, df_new, predicted_indices):
    """Row-level range flags for predicted source rows, with legacy-safe status."""
    positions = np.asarray(list(predicted_indices), dtype=int).ravel()
    features = (domain or {}).get("features", []) if isinstance(domain, dict) else []
    if domain is None:
        return {
            "status": "unavailable_legacy_or_missing_domain_metadata",
            "row_records": [
                {"position": int(pos), "status": "domain_metadata_unavailable", "outside_features": []}
                for pos in positions
            ],
            "n_rows_outside": 0,
            "n_cells_outside": 0,
            "warning": "Calibration-domain metadata are unavailable; extrapolation was not assessed.",
        }
    numeric = df_new.reset_index(drop=True).copy()
    records = []
    n_cells = 0
    for pos in positions:
        outside = []
        for item in features:
            name = item["name"]
            value = pd.to_numeric(pd.Series([numeric.at[int(pos), name]]), errors="coerce").iloc[0]
            if not np.isfinite(value) or value < item["min"] or value > item["max"]:
                outside.append(name)
        n_cells += len(outside)
        records.append({
            "position": int(pos),
            "status": "outside_stored_calibration_ranges" if outside else "within_stored_calibration_ranges",
            "outside_features": outside,
        })
    n_rows = sum(bool(row["outside_features"]) for row in records)
    return {
        "status": "evaluated_training_only_raw_feature_ranges",
        "row_records": records,
        "n_rows_outside": int(n_rows),
        "n_cells_outside": int(n_cells),
        "warning": (
            f"{n_rows} predicted row(s) contain {n_cells} predictor value(s) outside stored calibration ranges; interpret as extrapolation."
            if n_rows else "All predicted finite predictor values are within stored calibration ranges; this does not prove independent validity."
        ),
    }


def permutation_resolution_warning(n_valid, alpha=0.05):
    """Warn when the +1-corrected Monte Carlo p-value cannot reach alpha."""
    n_valid = int(n_valid)
    minimum = 1.0 / (n_valid + 1) if n_valid >= 0 else float("nan")
    if n_valid < 1 or minimum > float(alpha):
        return (
            f"Only {n_valid} valid permutation(s): minimum achievable p={minimum:.6g} "
            f"cannot reach alpha={alpha:g}. Increase valid permutations; do not claim p<{alpha:g}."
        )
    return ""


def validate_prediction_schema(df_new, feature_names=()):
    """Reject ambiguous duplicate input or saved-model predictor names."""
    if not isinstance(df_new, pd.DataFrame):
        raise TypeError("Prediction input must be a pandas DataFrame.")
    duplicated = df_new.columns[df_new.columns.duplicated()].tolist()
    if duplicated:
        names = sorted({str(c) for c in duplicated})
        raise ValueError(
            "Duplicate input column names are ambiguous and are not allowed: "
            + ", ".join(names[:12])
        )
    features = list(feature_names)
    feature_index = pd.Index(features)
    required_duplicates = feature_index[feature_index.duplicated()].tolist()
    if required_duplicates:
        names = sorted({str(c) for c in required_duplicates})
        raise ValueError(
            "The saved model contains duplicate required predictor names: "
            + ", ".join(names[:12])
        )
    return True


class ClosedPipeline:
    """Minimal closed pipeline that stores preprocessing + model + scaler
    and can transform + predict new raw data rows.
    """

    def __init__(
        self, model, scaler, feature_names, preprocessing, mean_centering_mean=None
    ):
        self.model = model
        self.scaler = scaler
        self.feature_names = list(feature_names)
        self.preprocessing = preprocessing
        # Column means estimated on the training data (Mean Centering only)
        self.mean_centering_mean = mean_centering_mean

    def transform(self, df_new):
        feats = self.feature_names
        validate_prediction_schema(df_new, feats)
        # Keep only the columns the model expects and force numeric conversion
        present = [f for f in feats if f in df_new.columns]
        if len(present) < len(feats):
            raise ValueError(
                f"New file is missing {len(feats) - len(present)} required feature(s). "
                f"First missing: { [f for f in feats if f not in df_new.columns][:6] }"
            )
        work = df_new[present].copy()
        # Handle European decimal commas and other non-numeric strings
        for col in work.columns:
            if work[col].dtype == object:
                work[col] = work[col].astype(str).str.replace(",", ".", regex=False)
        work = work.apply(pd.to_numeric, errors="coerce").replace(
            [np.inf, -np.inf], np.nan
        )

        if self.preprocessing == "Mean Centering":
            if self.mean_centering_mean is None:
                raise ValueError(
                    "This saved model uses Mean Centering but stores no centering "
                    "reference. Re-save the model with the current version."
                )
            X_raw = work.values
            mc = np.asarray(self.mean_centering_mean, dtype=float).ravel()
            if len(mc) != X_raw.shape[1]:
                raise ValueError(
                    f"Mean-centering reference length ({len(mc)}) does not match "
                    f"selected features ({X_raw.shape[1]}). Re-save the model with the current version."
                )
            X_proc = pd.DataFrame(X_raw - mc, columns=present, index=work.index)
        else:
            X_proc = work

        # Drop rows that still contain NaN after conversion
        good = X_proc.notna().all(axis=1)
        X_proc = X_proc.loc[good]
        if len(X_proc) == 0:
            raise ValueError(
                "No complete numeric rows remain after cleaning. "
                "Check that the predictor columns contain numbers (not sample names or text)."
            )
        if self.scaler is not None:
            X_scaled = self.scaler.transform(X_proc.values)
        else:
            X_scaled = X_proc.values
        return X_scaled, X_proc.index

    def predict(self, df_new):
        X_scaled, idx = self.transform(df_new)
        preds = np.asarray(self.model.predict(X_scaled)).ravel()
        return preds, idx


def current_application_sha256():
    """Hash the running source build; a hash identifies code, not scientific validity."""
    try:
        return hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    except (OSError, TypeError):
        return None


def saved_model_environment_warning(payload):
    """Describe a saved/current scikit-learn mismatch without blocking inspection."""
    saved = payload.get("run_metadata", {}).get("sklearn_version")
    if saved and str(saved) != str(sklearn.__version__):
        return (
            f"This model was saved with scikit-learn {saved}, but the running version is "
            f"{sklearn.__version__}. Predictions can differ or fail across versions; "
            "prefer the saved version or revalidate the model before scientific use."
        )
    return ""


def saved_model_application_build_warning(payload):
    """Warn when a trusted payload came from a different application source build."""
    saved = payload.get("application_sha256")
    current = current_application_sha256()
    if saved and current and str(saved) != str(current):
        return (
            f"Application build mismatch: saved SHA-256 {saved}; running SHA-256 {current}. "
            "The model remains loadable for backward compatibility, but prediction behavior "
            "and provenance should be revalidated. A matching hash identifies identical "
            "source bytes; it does not certify scientific validity."
        )
    return ""


def build_prediction_output_tables(
    df_new,
    predicted_indices,
    predictions,
    predictor_cols,
    payload,
    model_sha256=None,
    input_sha256=None,
):
    """Build traceable prediction/skipped-row/metadata tables by original file position."""
    original = df_new.reset_index(drop=True).copy()
    validate_prediction_schema(original, predictor_cols)
    positions = np.asarray(list(predicted_indices), dtype=int).ravel()
    predictions = np.asarray(predictions, dtype=float).ravel()
    if len(positions) != len(predictions):
        raise ValueError("Prediction count does not match retained source-row count.")
    if len(np.unique(positions)) != len(positions) or np.any(positions < 0) or np.any(
        positions >= len(original)
    ):
        raise ValueError("Predicted source-row positions are invalid or duplicated.")

    meta = payload.get("run_metadata", {})
    common = {
        "Saved_Model_Application_Version": payload.get("application_version"),
        "Prediction_Application_Version": APP_VERSION,
        "Saved_Model_Application_SHA256": payload.get("application_sha256"),
        "Prediction_Application_SHA256": current_application_sha256(),
        "Application_Build_Warning": saved_model_application_build_warning(payload),
        "Model_Format_Version": payload.get("format_version"),
        "Model_Run_ID": meta.get("run_id"),
        "Training_Dataset_SHA256": meta.get("data_sha256"),
        "Saved_Model_SHA256": model_sha256,
        "Prediction_Input_SHA256": input_sha256,
    }
    out = original.iloc[positions].copy().reset_index(drop=True)
    out.insert(0, "Original_Source_Row_Zero_Based", positions)
    out["Predicted"] = predictions
    domain_check = prediction_domain_diagnostics(
        payload.get("calibration_domain"), original, positions
    )
    out["Calibration_Domain_Status"] = [row["status"] for row in domain_check["row_records"]]
    out["Outside_Calibration_Features"] = ["; ".join(row["outside_features"]) for row in domain_check["row_records"]]
    for key, value in common.items():
        out[key] = value

    retained = np.zeros(len(original), dtype=bool)
    retained[positions] = True
    skipped_positions = np.flatnonzero(~retained)
    numeric = original.copy()
    for column in predictor_cols:
        if column not in numeric.columns:
            continue
        series = numeric[column]
        if series.dtype == object:
            series = series.astype(str).str.replace(",", ".", regex=False)
        numeric[column] = pd.to_numeric(series, errors="coerce").replace(
            [np.inf, -np.inf], np.nan
        )
    skipped_rows = []
    for position in skipped_positions:
        missing = [
            str(column)
            for column in predictor_cols
            if column in numeric.columns and pd.isna(numeric.at[position, column])
        ]
        reason = (
            "missing_or_nonfinite_predictor_values"
            if missing
            else "excluded_during_saved_pipeline_preprocessing"
        )
        skipped_rows.append(
            {
                "Original_Source_Row_Zero_Based": int(position),
                "Skip_Reason": reason,
                "Missing_Or_Nonfinite_Predictors": "; ".join(missing),
                **common,
            }
        )
    skipped = pd.DataFrame(
        skipped_rows,
        columns=[
            "Original_Source_Row_Zero_Based",
            "Skip_Reason",
            "Missing_Or_Nonfinite_Predictors",
            *common.keys(),
        ],
    )
    metadata = pd.DataFrame(
        [
            {"Item": key, "Value": value}
            for key, value in {
                **common,
                "Saved_Model_scikit_learn_Version": meta.get("sklearn_version"),
                "Prediction_scikit_learn_Version": sklearn.__version__,
                "Environment_Warning": saved_model_environment_warning(payload),
                "Calibration_Domain_Check": domain_check["status"],
                "Calibration_Domain_Warning": domain_check["warning"],
                "Predicted_Rows_Outside_Calibration_Ranges": domain_check["n_rows_outside"],
                "Predictor_Cells_Outside_Calibration_Ranges": domain_check["n_cells_outside"],
                "Calibration_Domain_Row_Records": json.dumps(domain_check["row_records"], ensure_ascii=False),
                "Input_Row_Count": len(original),
                "Predicted_Row_Count": len(out),
                "Skipped_Row_Count": len(skipped),
                "Source_Row_Definition": (
                    "Zero-based physical data-row position after CSV/Excel header parsing; "
                    "original dataframe index labels are not used as identifiers."
                ),
            }.items()
        ]
    )
    return out, skipped, metadata


def clean_prediction_input(df_new, feature_names):
    """Coerce only required predictors and report every newly missing cell."""
    features = list(feature_names)
    predictor_cols = features if features else list(df_new.columns)
    cleaned = df_new.copy()
    for column in predictor_cols:
        series = cleaned[column]
        if series.dtype == object:
            series = series.astype(str).str.replace(",", ".", regex=False)
        cleaned[column] = pd.to_numeric(series, errors="coerce").replace(
            [np.inf, -np.inf], np.nan
        )
    n_bad_cells = int(cleaned[predictor_cols].isna().sum().sum())
    return cleaned, predictor_cols, n_bad_cells


def _predict_legacy_saved_model(payload, df_new):
    """Reconstruct legacy RAP payloads without fitting on prediction data."""
    prep = payload.get("preprocessing", "Raw")
    features = list(payload.get("feature_names", []))
    mc_mean = payload.get("mean_centering_mean")
    if not features:
        raise ValueError("Saved model is missing feature names; cannot predict.")
    if prep == "Mean Centering" and mc_mean is not None:
        missing = [f for f in features if f not in df_new.columns]
        if missing:
            raise ValueError(f"Missing features: {missing[:8]}...")
        X_raw = df_new[features].apply(pd.to_numeric, errors="coerce").values
        X_proc = pd.DataFrame(X_raw - mc_mean, columns=features, index=df_new.index)
    elif prep == "Mean Centering":
        raise ValueError(
            "This legacy model has no stored training mean. Refusing to center on "
            "new data; re-save it with the current app."
        )
    else:
        X_proc_df = apply_preprocessing(df_new, method=prep)
        missing = [f for f in features if f not in X_proc_df.columns]
        if missing:
            raise ValueError(f"After preprocessing, missing features: {missing[:8]}...")
        X_proc = X_proc_df[features].apply(pd.to_numeric, errors="coerce")
    X_proc = X_proc.dropna()
    if len(X_proc) == 0:
        raise ValueError("No complete rows remain after preprocessing.")
    scaler = payload.get("scaler")
    X_scaled = scaler.transform(X_proc.values) if scaler is not None else X_proc.values
    predictions = np.asarray(payload["model"].predict(X_scaled)).ravel()
    return predictions, X_proc.index


def predict_with_saved_payload(payload, df_new):
    """Apply a trusted saved payload without refitting or recentering new data."""
    pipe = payload.get("pipeline")
    if isinstance(pipe, ClosedPipeline):
        return pipe.predict(df_new)
    if isinstance(payload.get("pipeline_args"), dict):
        return ClosedPipeline(**payload["pipeline_args"]).predict(df_new)
    return _predict_legacy_saved_model(payload, df_new)


def write_prediction_workbook(save_path, out, skipped, prediction_metadata):
    """Write prediction tables and their mandatory lossless overflow companion."""
    with pd.ExcelWriter(save_path, engine="openpyxl") as writer:
        _write_excel_table(out, writer, "Predictions")
        _write_excel_table(skipped, writer, "Skipped_Rows")
        _write_excel_table(prediction_metadata, writer, "Prediction_Metadata")
    overflow_path = Path(save_path).with_suffix(".overflow.json")
    overflow_path.write_text(
        json.dumps(
            _excel_overflow_sidecar(writer, save_path),
            ensure_ascii=False,
            indent=2,
            allow_nan=False,
        ),
        encoding="utf-8",
    )
    return overflow_path

# ==============================================================================
# WIZARD DIALOG FOR DATA SETUP
# ==============================================================================


# ==============================================================================
# UNIFIED FIT/VALIDATION ENGINE (deployment, nested Q² and full-pipeline scramble)
# ==============================================================================


def feature_selection_plan(X, feat_method, ui):
    """Explicit, reproducible selector settings; no hidden p<=5 bypass."""
    fast = bool(ui.get("is_fast", False))
    n_features = X.shape[1]
    plan = {
        "method_requested": feat_method,
        "max_features": min(n_features, 40 if fast else 80),
        "vip_threshold": 1.0,
        "vip_components": 3 if fast else 5,
        "abs_corr_threshold": 0.3,
        "interval_width": max(5, n_features // 20),
        "max_intervals": 3 if fast else 8,
    }
    return plan


def _evaluate_feature_selector(feat_method, X, y, plan, groups=None):
    """Execute one requested selector and return mask/reason/diagnostics."""
    if feat_method == "VIP (PLS)":
        mask, scores = select_features_by_vip(X, y, max_features=plan["max_features"], vip_threshold=plan["vip_threshold"], n_components=plan["vip_components"])
        threshold = plan["vip_threshold"]
        fallback_label = "top-VIP"
        reason = f"VIP >= {threshold}, at most {plan['max_features']} features"
    elif feat_method == "Correlation":
        mask, scores = select_features_by_correlation(X, y, max_features=plan["max_features"], abs_corr_threshold=plan["abs_corr_threshold"])
        threshold = plan["abs_corr_threshold"]
        fallback_label = "top-|r|"
        reason = f"Pearson |r| >= {threshold}, at most {plan['max_features']} features"
    elif feat_method == "Interval (block-based)":
        width = plan["interval_width"]
        if X.shape[1] <= width or len(y) < 8:
            return None, f"Interval selection not applicable: requires > interval width ({width}) and n >= 8; all features retained", {"early_return": True}
        mask, _, diagnostics = select_features_interval(X, y, interval_width=width, max_intervals=plan["max_intervals"], return_diagnostics=True, groups=groups)
        return mask, f"Sequential forward block PLS; width={width}, max blocks={plan['max_intervals']}", diagnostics
    else:
        raise ValueError(f"Unknown feature-selection method: {feat_method}")
    threshold_count = int(np.sum(scores >= threshold))
    fallback = threshold_count == 0
    if fallback:
        reason += f"; no feature met the threshold, so a deterministic {fallback_label} fallback was used"
    diagnostics = {
        "threshold_pass_count": threshold_count, "fallback_used": fallback,
        "cap_applied": threshold_count > plan["max_features"],
        "score_min": float(np.min(scores)), "score_max": float(np.max(scores)),
    }
    return mask, reason, diagnostics


def compute_feature_selection(X, y, feat_method, ui, cache=None, groups=None):
    """Return an explicit selection outcome. Errors are never converted to all-True masks."""
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=float).ravel()
    plan = feature_selection_plan(X, feat_method, ui)
    outcome = {
        "mask": np.ones(X.shape[1], dtype=bool),
        "applied": False,
        "reason": "No feature selection requested",
        "status": "not_requested",
        "evaluated": False,
        "settings": plan,
        "requested": feat_method,
        "diagnostics": {},
    }
    if feat_method == "None" or X.shape[1] <= 1:
        if X.shape[1] <= 1 and feat_method != "None":
            outcome["reason"] = "Only one predictor is available"
            outcome["status"] = "not_applicable"
        return outcome
    if feat_method == "VIP (PLS)" and len(y) < 5:
        outcome["reason"] = (
            "VIP not applied because training n < 5; all features retained"
        )
        outcome["status"] = "not_applicable"
        outcome["diagnostics"] = {"early_return": True, "training_n": len(y)}
        return outcome
    group_digest = (
        "none"
        if groups is None
        else hashlib.sha256(np.asarray(groups, dtype=str).tobytes()).hexdigest()
    )
    key = (
        feat_method,
        repr(sorted(plan.items())),
        hashlib.sha256(X.tobytes()).hexdigest(),
        hashlib.sha256(y.tobytes()).hexdigest(),
        group_digest,
    )
    if cache is not None and key in cache:
        return cache[key]
    try:
        mask, reason, selector_diagnostics = _evaluate_feature_selector(
            feat_method, X, y, plan, groups
        )
    except _RunCancelled:
        raise
    except Exception as exc:
        raise RuntimeError(f"Feature selection '{feat_method}' failed: {exc}") from exc
    if mask is None:
        outcome.update(status="not_applicable", reason=reason, diagnostics=selector_diagnostics)
        if cache is not None:
            cache[key] = outcome
        return outcome
    mask = np.asarray(mask, dtype=bool).ravel()
    if mask.shape != (X.shape[1],) or int(mask.sum()) == 0:
        raise RuntimeError(
            f"Feature selection '{feat_method}' produced an invalid empty mask."
        )
    reduced = int(mask.sum()) < X.shape[1]
    outcome.update(
        {
            "mask": mask.copy(),
            "applied": reduced,
            "evaluated": True,
            "status": "applied_reduced" if reduced else "evaluated_all_retained",
            "reason": (
                reason
                if reduced
                else reason + "; all features retained (no dimensionality reduction)"
            ),
        }
    )
    outcome["diagnostics"] = selector_diagnostics
    if cache is not None:
        cache[key] = outcome
    return outcome


def _knn_max_k(n_training, min_inner_training):
    """Single executable kNN feasibility rule used by tuning and metadata."""
    return int(
        min(10, max(1, int(n_training) // 3), max(1, int(min_inner_training)))
    )


def _knn_grid_description(is_fast):
    rule = "max_k=min(10,max(1,n//3),max(1,min_inner_train))"
    return (
        "subset {1,3,5,max_k}, values<=max_k; " + rule
        if is_fast
        else "1..max_k; " + rule
    )


def _tune_components_policy(name, X, y, fast, min_inner_train, run_grid, choose, seed, inner_cv, groups):
    family = "PLSR" if "PLSR" in name else "PCR"
    max_comp = 2 if fast else 5
    max_possible = max(1, min(max_comp, len(y) - 2, X.shape[1], max(1, min_inner_train - 1)))
    values = list(range(1, max_possible + 1))
    def build(nc):
        return SafePLSRegression(max_components=nc) if family == "PLSR" else PipelinePCARegression(max_components=nc)
    return choose(run_grid(build, values, X, y, seed, inner_cv, groups), min(2, max_possible))


def _tune_scalar_policy(name, policy, X, y, fast, run_grid, choose, seed, inner_cv, groups):
    if policy == "alpha":
        values = ([0.1, 1.0, 10.0] if name == "Ridge" else [0.001, 0.01, 0.1]) if fast else [1e-4, 1e-3, 0.01, 0.1, 0.5, 1.0, 5.0, 10.0, 50.0, 100.0]
        default = 1.0 if name == "Ridge" else 0.01
    elif policy == "svr_C":
        values, default = ([0.1, 1.0, 10.0] if fast else [0.1, 1.0, 10.0, 100.0]), 10.0
    elif policy == "gpr_length":
        values, default = ([0.5, 1.0, 2.0] if fast else [0.1, 0.5, 1.0, 2.0, 5.0]), 1.0
    elif policy == "mlp_alpha":
        values, default = ([1e-3, 0.01, 0.1] if fast else [1e-4, 1e-3, 0.01, 0.1]), 0.01
    else:
        raise ValueError(f"Unsupported scalar tuning policy: {policy}")
    return choose(run_grid(lambda value: _make_model(name, alpha=value), values, X, y, seed, inner_cv, groups), default)


def _tune_knn_policy(X, y, fast, min_inner_train, run_grid, choose, seed, inner_cv, groups):
    max_k = _knn_max_k(len(y), min_inner_train)
    values = list(range(1, max_k + 1)) if not fast else sorted(set([k for k in (1, 3, 5) if k <= max_k] + [max_k]))
    return choose(run_grid(lambda k: KNeighborsRegressor(n_neighbors=k), values, X, y, seed, inner_cv, groups), min(5, max_k))


def tune_hyperparameters_nested(
    name, X_train, y_train, ui, seed, groups=None, provenance=None,
    fold_preprocessor=None,
):
    """Hyperparameter selection with actual inner-fold provenance."""
    fast = bool(ui.get("is_fast", False))
    inner_cv = 2 if fast else 3
    policy = MODEL_REGISTRY[name]["tuning"]
    grid_records = []

    def run_grid(build, values, X, y, grid_seed, cv_folds=None, grid_groups=None):
        values = list(values)
        requested = cv_folds or min(3, max(2, len(y) // 5))
        actual = _effective_cv_folds(y, requested, grid_groups)
        record = {
            "requested_folds": int(requested),
            "actual_folds": int(actual),
            "performed": bool(len(y) >= 4 and values),
            "candidate_count": len(values),
        }
        grid_records.append(record)
        result = _cv_grid_search(
            build, values, X, y, grid_seed, cv_folds, grid_groups, provenance=record,
            fold_preprocessor=fold_preprocessor,
        )
        return result, record

    def choose(result_and_record, default):
        result, record = result_and_record
        if result is None:
            record.update(
                default_used=True,
                default_value=default,
                selected_value=default,
                selection_reason=(
                    record.get("selection_reason", "")
                    + " Documented default used because no finite grid result was available."
                ).strip(),
            )
            return default
        record["default_used"] = False
        return result[0]

    chosen_alpha, chosen_nc, chosen_tree = None, None, None
    tree_details = None
    inner_splits_for_limits = _cv_splits(
        X_train, y_train, inner_cv, seed, groups
    )
    min_inner_train = (
        min((len(tr) for tr, _ in inner_splits_for_limits), default=len(y_train))
    )
    if policy == "components":
        chosen_nc = _tune_components_policy(name, X_train, y_train, fast, min_inner_train, run_grid, choose, seed, inner_cv, groups)
    elif policy in {"alpha", "svr_C", "gpr_length", "mlp_alpha"}:
        chosen_alpha = _tune_scalar_policy(name, policy, X_train, y_train, fast, run_grid, choose, seed, inner_cv, groups)
    elif policy == "tree":
        if fast:
            chosen_tree, tree_details = _select_tree_params_light(
                name, X_train, y_train, seed=seed,
                full=False, groups=groups,
                return_details=True, fold_preprocessor=fold_preprocessor,
            )
        else:
            chosen_tree, tree_details = _select_tree_params_repeated_cv(
                name, X_train, y_train, seed=seed,
                full=_extended_tree_grid(ui), groups=groups,
                n_splits=inner_cv, n_repeats=2,
                fold_preprocessor=fold_preprocessor,
            )
    elif policy == "k":
        chosen_nc = _tune_knn_policy(X_train, y_train, fast, min_inner_train, run_grid, choose, seed, inner_cv, groups)
    elif policy == "none":
        pass
    else:
        raise ValueError(f"Unknown tuning policy '{policy}' for model {name}")
    if provenance is not None:
        provenance.update(
            {
                "policy": policy,
                "feature_selection_nested_in_inner_folds": fold_preprocessor is not None,
                "inner_fold_preprocessing": (
                    "feature selection, optional Stepwise, mean handling and StandardScaler refitted on each inner-training fold"
                    if fold_preprocessor is not None else "StandardScaler only"
                ),
                "grid_rule": _knn_grid_description(fast) if policy == "k" else None,
                "minimum_inner_training_rows": int(min_inner_train),
                "inner_grid_searches": grid_records,
                "tree_tuning_design": (
                    tree_details["design"] if tree_details is not None else None
                ),
                "tree_tuning": tree_details,
            }
        )
    return chosen_alpha, chosen_nc, chosen_tree


def _actual_fitted_components(name, model):
    """Actual latent dimension after feature-retention/sample caps; None otherwise."""
    if "PLSR" in name and hasattr(model, "pls"):
        return int(model.pls.n_components)
    if "PCR" in name and hasattr(model, "pca"):
        return int(model.pca.n_components_)
    return None


def _adjusted_r2_policy(name, model, p_vars, effective_rank):
    """Return descriptive model df, proxy label and coefficient floor."""
    coefficient_floor = None
    if name == "OLS MLR":
        p_for_adj = effective_rank
    elif "PLSR" in name or "PCR" in name:
        p_for_adj = int(
            model.pls.n_components if "PLSR" in name else model.pca.n_components_
        )
    elif name == "Ridge":
        p_for_adj = p_vars
    elif name in ("Lasso", "ElasticNet"):
        scaled_coefs = np.asarray(model.estimator.coef_, dtype=float).ravel()
        coefficient_floor = float(
            np.finfo(float).eps
            * max(1.0, float(np.max(np.abs(scaled_coefs))) if len(scaled_coefs) else 1.0)
            * 100.0
        )
        p_for_adj = int(np.sum(np.abs(scaled_coefs) > coefficient_floor))
    else:
        p_for_adj = p_vars

    if name not in _LINEAR_MODELS:
        proxy_type = "not_applicable_nonlinear"
    elif name == "OLS MLR":
        proxy_type = "standardized_fitted_design_effective_rank"
    elif "PLSR" in name or "PCR" in name:
        proxy_type = "actual_fitted_component_count"
    elif name == "Ridge":
        proxy_type = "all_fitted_predictors_descriptive_upper_bound"
    elif name in ("Lasso", "ElasticNet"):
        proxy_type = "scaled_y_coefficients_above_relative_floor"
    else:
        proxy_type = "selected_predictor_count"
    return p_for_adj, proxy_type, coefficient_floor


def _ols_inference_statistics(
    name, groups_train, feat_method, effective_rank, p_vars,
    n_obs, y_train, y_hat_train, r2_train,
):
    """Classical s/F only for prespecified full-rank independent-row OLS."""
    status = "not_applicable"
    if name == "OLS MLR":
        if groups_train is not None:
            status = "descriptive_only_grouped_errors"
        elif feat_method != "None":
            status = "descriptive_only_post_selection"
        elif effective_rank < p_vars:
            status = "undefined_rank_deficient_OLS"
        elif n_obs - effective_rank - 1 <= 0:
            status = "undefined_nonpositive_residual_df"
        else:
            status = "classical_prespecified_full_rank_OLS"
    if status != "classical_prespecified_full_rank_OLS":
        return status, float("nan"), float("nan")
    df_resid = n_obs - effective_rank - 1
    rss = float(np.sum((y_train - y_hat_train) ** 2))
    std_err = float(math.sqrt(rss / df_resid))
    if effective_rank > 0 and 0 <= r2_train < 1.0:
        f_stat = float((r2_train / effective_rank) / ((1.0 - r2_train) / df_resid))
    elif effective_rank > 0 and r2_train >= 1.0:
        f_stat = float("inf")
    else:
        f_stat = float("nan")
    return status, std_err, f_stat


def _raw_coefficients_and_importance(
    model, scaler, final_mean, y_train, feature_names, Xtr
):
    """Extract raw equations and labelled importance through one shared policy."""
    if scaler is None:
        coefficients = np.asarray(getattr(model, "coef_", []), dtype=float).ravel()
        intercept = float(getattr(model, "intercept_", float("nan")))
        importance = np.full(len(coefficients), np.nan, dtype=float)
        return coefficients, intercept, importance, "intercept_only_no_supported_predictors"
    scale_std = scaler.scale_.copy()
    scale_std[scale_std == 0] = 1.0
    scale_mean = scaler.mean_
    if hasattr(model, "coef_"):
        sc_coefs = np.asarray(model.coef_, dtype=float).ravel()
        coefs_unscaled = sc_coefs / scale_std
        raw_int = getattr(model, "intercept_", 0.0)
        raw_int_val = float(raw_int.item() if hasattr(raw_int, "item") else raw_int)
        intercept_before_center = raw_int_val - np.sum(
            (sc_coefs * scale_mean) / scale_std
        )
        coefficients = coefs_unscaled
        intercept = intercept_before_center - np.sum(coefs_unscaled * final_mean)
        y_sd = float(np.std(y_train, ddof=0))
        if np.isfinite(y_sd) and y_sd > 0:
            importance = sc_coefs.copy() / y_sd
            basis = "standardized_coefficient_X_and_y"
        else:
            importance = np.full(len(sc_coefs), np.nan)
            basis = "undefined_zero_target_variance"
    elif hasattr(model, "feature_importances_"):
        coefficients = np.asarray(model.feature_importances_).ravel()
        intercept = float("nan")
        importance = coefficients.copy()
        basis = "tree_impurity_importance"
    else:
        coefficients = np.zeros(len(feature_names))
        intercept = float("nan")
        importance = np.zeros(len(feature_names))
        basis = "univariate_absolute_correlation"
        for j in range(Xtr.shape[1]):
            if np.std(Xtr[:, j]) > 0 and np.std(y_train) > 0:
                c = np.corrcoef(Xtr[:, j], y_train)[0, 1]
                importance[j] = abs(c) if np.isfinite(c) else 0.0
    return coefficients, intercept, importance, basis


def fit_model_pipeline(
    name,
    X_train,
    y_train,
    X_eval,
    ui,
    seed,
    feature_names_all=None,
    selection_cache=None,
    groups_train=None,
):
    """Complete fitted procedure. All data-driven steps use X_train/y_train only."""
    X_train = np.asarray(X_train, dtype=float)
    X_eval = np.asarray(X_eval, dtype=float)
    y_train = np.asarray(y_train, dtype=float).ravel()
    feat_method = ui.get("feat_method", "None")
    prep_method = ui.get("prep_method", "Raw")
    outcome = compute_feature_selection(
        X_train, y_train, feat_method, ui, selection_cache, groups_train
    )
    mask = outcome["mask"]
    base_names = np.asarray(
        (
            feature_names_all
            if feature_names_all is not None
            else [f"Feature_{i}" for i in range(X_train.shape[1])]
        ),
        dtype=object,
    )
    names_after_fs = base_names[mask]
    Xtr_fs = X_train[:, mask]
    Xev_fs = X_eval[:, mask]

    if prep_method == "Mean Centering":
        mean_before_step = np.mean(Xtr_fs, axis=0)
        Xtr_work = Xtr_fs - mean_before_step
        Xev_work = Xev_fs - mean_before_step
    else:
        mean_before_step = np.zeros(Xtr_fs.shape[1])
        Xtr_work, Xev_work = Xtr_fs, Xev_fs

    if name == "Stepwise MLR":
        step_sel, _, _ = stepwise_regression_fit(
            Xtr_work, y_train, max_vars=15, return_trace=True, groups=groups_train
        )
        step_sel = np.asarray(step_sel, dtype=int)
        stepwise_intercept_only = len(step_sel) == 0
    else:
        step_sel = np.arange(Xtr_work.shape[1])
        stepwise_intercept_only = False
    feature_names = names_after_fs[step_sel]
    final_mean = mean_before_step[step_sel]
    Xtr_final = Xtr_work[:, step_sel]
    Xev_final = Xev_work[:, step_sel]

    def inner_fold_preprocessor(train_indices, validation_indices):
        """Refit every data-driven step on one inner-training fold only."""
        fold_X_train = X_train[train_indices]
        fold_y_train = y_train[train_indices]
        fold_groups = (
            None if groups_train is None else np.asarray(groups_train)[train_indices]
        )
        fold_outcome = compute_feature_selection(
            fold_X_train, fold_y_train, feat_method, ui, None, fold_groups
        )
        fold_mask = fold_outcome["mask"]
        fold_Xtr = fold_X_train[:, fold_mask]
        fold_Xev = X_train[validation_indices][:, fold_mask]
        if prep_method == "Mean Centering":
            fold_mean = np.mean(fold_Xtr, axis=0)
            fold_Xtr = fold_Xtr - fold_mean
            fold_Xev = fold_Xev - fold_mean
        if name == "Stepwise MLR":
            fold_step, _, _ = stepwise_regression_fit(
                fold_Xtr, fold_y_train, max_vars=15, return_trace=True,
                groups=fold_groups,
            )
            fold_step = np.asarray(fold_step, dtype=int)
            fold_Xtr = fold_Xtr[:, fold_step]
            fold_Xev = fold_Xev[:, fold_step]
        if fold_Xtr.shape[1] == 0:
            return fold_Xtr, fold_Xev
        fold_scaler = StandardScaler().fit(fold_Xtr)
        return fold_scaler.transform(fold_Xtr), fold_scaler.transform(fold_Xev)

    tuning_provenance = {}
    if stepwise_intercept_only:
        scaler = None
        Xtr, Xev = Xtr_final, Xev_final
        chosen_alpha = chosen_nc = chosen_tree = None
        tuning_provenance = {
            "policy": "none",
            "status": "intercept_only_no_supported_predictor",
            "reason": "No predictor satisfied the training-only Stepwise gates.",
        }
        model = InterceptOnlyRegressor()
    else:
        scaler = StandardScaler().fit(Xtr_final)
        Xtr = scaler.transform(Xtr_final)
        Xev = scaler.transform(Xev_final)
        chosen_alpha, chosen_nc, chosen_tree = tune_hyperparameters_nested(
            name, X_train, y_train, ui, seed, groups_train,
            provenance=tuning_provenance,
            fold_preprocessor=inner_fold_preprocessor,
        )
        model = _make_model(
            name, alpha=chosen_alpha, n_components=chosen_nc, tree=chosen_tree
        )
    model.fit(Xtr, y_train)
    y_hat_train = np.asarray(model.predict(Xtr)).ravel()
    y_hat_eval = np.asarray(model.predict(Xev)).ravel()

    n_obs = len(y_train)
    p_vars = len(feature_names)
    effective_rank = (
        int(
            max(
                0,
                np.linalg.matrix_rank(np.column_stack([np.ones(n_obs), Xtr])) - 1,
            )
        )
        if name == "OLS MLR"
        else None
    )
    r2_train = (
        float(r2_score(y_train, y_hat_train))
        if n_obs > 1 and np.std(y_train) > 0
        else float("nan")
    )
    rmsec = float(math.sqrt(mean_squared_error(y_train, y_hat_train)))
    # Adjusted R² is descriptive; classical s/F require prespecified full-rank OLS.
    p_for_adj, adjusted_r2_proxy_type, adjusted_r2_coefficient_floor = _adjusted_r2_policy(
        name, model, p_vars, effective_rank
    )
    r2_adj = (
        adjusted_r2(r2_train, n_obs, p_for_adj)
        if name in _LINEAR_MODELS else float("nan")
    )
    inference_status, std_err, f_stat = _ols_inference_statistics(
        name, groups_train, feat_method, effective_rank, p_vars,
        n_obs, y_train, y_hat_train, r2_train,
    )

    vip_scores = (
        calculate_vip(model.pls, Xtr)
        if ("PLSR" in name and hasattr(model, "pls"))
        else None
    )
    last_coefs, last_intercept, importance_values, importance_basis = (
        _raw_coefficients_and_importance(
            model, scaler, final_mean, y_train, feature_names, Xtr
        )
    )

    return {
        "model": model,
        "scaler": scaler,
        "feature_names": feature_names,
        "Xtr": Xtr,
        "Xte": Xev,
        "y_train": y_train,
        "y_hat_train": y_hat_train,
        "y_hat_eval": y_hat_eval,
        "r2_train": r2_train,
        "r2_adj": r2_adj,
        "rmsec": rmsec,
        "std_err": std_err,
        "f_stat": f_stat,
        "n_obs": n_obs,
        "p_vars": p_vars,
        "adjusted_r2_model_df": int(p_for_adj) if name in _LINEAR_MODELS else None,
        "adjusted_r2_residual_df": (
            int(n_obs - p_for_adj - 1) if name in _LINEAR_MODELS else None
        ),
        "adjusted_r2_proxy_type": adjusted_r2_proxy_type,
        "adjusted_r2_coefficient_floor": adjusted_r2_coefficient_floor,
        "effective_rank": effective_rank,
        "fitted_predictor_count": int(p_vars),
        "inference_status": inference_status,
        "coefficients": last_coefs,
        "intercept": last_intercept,
        "importance_values": importance_values,
        "importance_basis": importance_basis,
        "vip_scores": vip_scores,
        "chosen_alpha": chosen_alpha,
        "chosen_n_components": chosen_nc,
        "actual_fitted_n_components": _actual_fitted_components(name, model),
        "optimized_model_provenance": _optimized_model_provenance(name, model),
        "chosen_tree": chosen_tree,
        "tuning_provenance": tuning_provenance,
        "mean_centering_mean": (
            final_mean.copy() if prep_method == "Mean Centering" else None
        ),
        "training_groups": (
            None
            if groups_train is None
            else np.asarray(groups_train, dtype=object).copy()
        ),
        "stepwise_fallback_used": False,
        "stepwise_intercept_only": bool(stepwise_intercept_only),
        "stepwise_no_supported_predictor_reason": (
            "No predictor satisfied the training-only Stepwise gates; intercept-only model used."
            if stepwise_intercept_only else ""
        ),
        "calibration_domain": build_calibration_domain(
            Xtr_fs[:, step_sel], feature_names
        ),
        "selection": outcome,
    }


"""Pure manuscript Methods and run-manifest report builders (no Tk imports)."""


def build_methods_text(detailed_results):
    if not detailed_results:
        raise ValueError("No model results available")
    first = next(iter(detailed_results.values()), {})
    meta = first.get("run_metadata", {})
    lines = ["METHODS (Regression Analyzer Pro)", "=" * 72, ""]
    if meta:
        lines += [
            "Run ID: %s | Dataset SHA256: %s | Display prefix: %s"
            % (
                meta.get("run_id"),
                meta.get("data_sha256"),
                meta.get("data_sha256_prefix", str(meta.get("data_sha256", ""))[:16]),
            ),
            "Dataset hash scope: " + str(meta.get("data_hash_includes")),
            "Versions: numpy %s, pandas %s, sklearn %s"
            % (
                meta.get("numpy_version"),
                meta.get("pandas_version"),
                meta.get("sklearn_version"),
            ),
            f"Validation: {meta.get('validation_mode')} | Split: {meta.get('split_algorithm')} | Test fraction: {meta.get('test_size')}",
            f"Requested repeats: {meta.get('requested_repeats', meta.get('random_split_repeats'))} | Speed: {meta.get('speed_mode')}",
            f"Preprocessing: {meta.get('preprocessing')} | StandardScaler fitted on training X for every model",
            f"Target scaling: {meta.get('target_scaling_policy')}",
            f"Feature selection requested: {meta.get('feature_selection_requested')}",
            "Q²: " + first.get("q2_method", "Fully nested Q²"),
            f"Requested folds: outer={meta.get('requested_outer_cv_folds', meta.get('outer_cv_folds'))}; inner tuning={meta.get('requested_inner_tuning_cv_folds', meta.get('inner_tuning_cv_folds'))}; actual outer folds by model={meta.get('actual_outer_folds_by_model', {})}; base seed={meta.get('base_seed')}",
            f"Seed rules: repeat {meta.get('repeat_seed_rule')}; Q² {meta.get('q2_outer_seed_rule')}; inner {meta.get('inner_seed_rule')}",
            f"Tuning grids (policy): {json.dumps(meta.get('tuning_grids', {}), ensure_ascii=False)}",
            f"Scramble seed policy: {meta.get('scramble_seed_policy')}",
            f"Base feature names: {meta.get('base_feature_names')}",
            "Feature selection, Stepwise, scaling and inner tuning were repeated on each outer-training fold; all data-driven steps were also refitted inside each inner-tuning training fold.",
            "Golbraikh–Tropsha: classic absolute form with R² > 0.6, differences < 0.1, and 0.85 ≤ k,k′ ≤ 1.15.",
            "",
            "Per model (settings/predictions/equations from the prespecified first completed repeat, "
            f"seed {representative_repeat_seed(first)}; table metrics averaged):",
        ]
    for name, res in detailed_results.items():
        representative = representative_repeat_metrics(res)
        lines += [
            f"  - {name}:",
            f"      selector status: {res.get('feature_selection_status')}; reduced: {res.get('feature_selection_applied')}; reason: {res.get('feature_selection_reason')}",
            f"      selector settings: {res.get('feature_selection_settings')}; diagnostics: {res.get('feature_selection_diagnostics')}",
            f"      alpha/C/length={res.get('chosen_alpha')}; selected components/k={res.get('chosen_n_components')}; actual fitted components={res.get('actual_fitted_n_components')}; outer-fold actual components={res.get('actual_fitted_n_components_by_outer_fold')}; tree={res.get('chosen_tree')}",
            "      GPR length above is the CV-selected initial value; final optimized state: "
            + json.dumps(res.get("optimized_model_provenance", {}), ensure_ascii=False),
            f"      deployment tuning provenance: {json.dumps(res.get('deployment_tuning_provenance', {}), ensure_ascii=False)}",
            "      outer-fit feature/hyperparameter stability: "
            + json.dumps(build_selection_stability_summary(res), ensure_ascii=False),
            f"      representative Q²={_metric_float(representative.get('q2_cv')):.6g}; averaged Q²={res.get('q2_cv', float('nan')):.6g}",
            f"      model warnings: {json.dumps(res.get('model_warnings', []), ensure_ascii=False)}",
            f"      Stepwise intercept-only/no-supported-predictor state: {res.get('stepwise_intercept_only', False)}; {res.get('stepwise_no_supported_predictor_reason', '')}",
            f"      repeats completed/requested: {res.get('n_repeats_completed', res.get('n_repeats'))}/{res.get('n_repeats_requested', res.get('n_repeats'))}; representative repeat zero-based={res.get('representative_repeat_index_zero_based')}",
            f"      representative split SHA256: {res.get('representative_split_sha256')}",
            f"      training diagnostics: {res.get('outlier_diagnostic_summary', 'not recorded')}; status={res.get('outlier_diagnostic_status', {})}",
        ]
    lines += [
        "",
        "Stepwise selection is numerically conditioned on training-only standardized X/y; full-rank candidate covariance uses SVD rather than pinv(XᵀX) or absolute SE offsets. Every eligible forward candidate is evaluated before deterministic ranking by entry p-value, BIC, quick-CV and feature-content digest, making column enumeration order irrelevant. Entry requires p-enter, BIC improvement and the applicable 12 <= n < 50 quick-CV gate. Backward removal uses p_remove only and iterates until every remaining eligible predictor satisfies that threshold; BIC/CV are refreshed afterward. Its p-values are screening criteria, not confirmatory post-selection inference.",
        "Final model-family ranking uses calibration-only nested Q² in Calibration_Model_Selection. Model_Comparison ranks holdout RMSEP only as an exploratory diagnostic; selecting from it makes holdout performance selection-contaminated.",
        "Pairwise Bonferroni, Holm and BH corrections use valid completed tests; every planned pair, planned/valid/excluded counts and per-pair status are exported, and undefined p-values remain Undefined.",
        "Adjusted R² is descriptive for linear models; residual s and Fisher F are reported only for prespecified full-rank independent-row OLS MLR with no feature selection requested; grouped OLS is descriptive-only.",
        "The representative repeat is prespecified as the first completed repeat without metric inspection. Highest-external-R² summaries are exploratory only and are not used for equations, deployment, GT or intervals. Final model family is selected by calibration-only nested Q²; any all-model holdout ranking is exploratory, so an untouched new experiment/site/season is required for final validation.",
        "Statistical diagnostics use a hierarchy: averaged Q²/R² ≤ 0 fails mean-baseline skill; R²_Ext > 0.6 is a GT component, Q² ≥ 0.5 and CCC ≥ 0.85 are explicitly QSAR-derived screening conventions, RPD bands are context-dependent heuristics, and RMSEC/RMSEP acceptance requires optional user response-unit tolerances. Representative GT cannot override averaged failure. Raw-equation prediction parity and calibration/validation exact-row/group-overlap checks are included. References: Chicco et al. (2021), DOI 10.7717/peerj-cs.623; Golbraikh and Tropsha (2002), DOI 10.1016/S1093-3263(01)00123-1; Chirico and Gramatica (2012), DOI 10.1021/ci300084j; Wadoux and Minasny (2024), DOI 10.1016/j.ecoinf.2024.102820.",
    ]
    return "\n".join(lines)


def build_manifest_rows(meta):
    """Flatten a run manifest without silently truncating oversized Excel cells."""
    rows = []
    for key, value in meta.items():
        value = json.dumps(value, ensure_ascii=False) if isinstance(value, (dict, list)) else value
        if isinstance(value, str) and len(value) > _EXCEL_CELL_TEXT_LIMIT:
            value = (
                f"[Full value is preserved in the companion provenance JSON sidecar; "
                f"run_metadata key: {key}]"
            )
        rows.append({"Item": key, "Value": value})
    return rows


def _json_safe(value):
    """Convert NumPy/pandas values and nonfinite floats to strict JSON values."""
    if isinstance(value, dict):
        return {str(k): _json_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, np.ndarray, pd.Index)):
        return [_json_safe(v) for v in list(value)]
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, float) and not np.isfinite(value):
        return None
    if value is None or isinstance(value, (str, int, float, bool)):
        return value
    return str(value)


def build_provenance_sidecar(detailed_results):
    """Return lossless strict JSON with content-addressed shared metadata."""
    metadata_registry = {}
    metadata_refs = {}
    for name, res in detailed_results.items():
        safe_meta = _json_safe(res.get("run_metadata", {}))
        canonical = json.dumps(
            safe_meta,
            sort_keys=True,
            ensure_ascii=False,
            allow_nan=False,
            separators=(",", ":"),
        )
        digest = hashlib.sha256(canonical.encode("utf-8")).hexdigest()
        metadata_registry.setdefault(digest, safe_meta)
        metadata_refs[name] = {"run_metadata_sha256": digest}
    return _json_safe(
        {
            "format": "RAP_PROVENANCE_2",
            "application_version": APP_VERSION,
            "run_metadata_registry": metadata_registry,
            "run_metadata_by_model": metadata_refs,
            "models": {
                name: {
                    "representative_repeat_index_zero_based": res.get(
                        "representative_repeat_index_zero_based"
                    ),
                    "representative_repeat_seed": res.get("representative_repeat_seed"),
                    "representative_split_sha256": res.get("representative_split_sha256"),
                    "external_best_repeat_index_zero_based": res.get(
                        "external_best_repeat_index_zero_based"
                    ),
                    "external_best_repeat_seed": res.get("external_best_repeat_seed"),
                    "external_best_split_sha256": res.get("external_best_split_sha256"),
                    "external_best_selection_status": external_best_selection_status(res),
                    "repeat_provenance": res.get("repeat_provenance", []),
                    "selection_stability_summary": build_selection_stability_summary(res),
                    "deployment_tuning_provenance": res.get(
                        "deployment_tuning_provenance", {}
                    ),
                }
                for name, res in detailed_results.items()
            },
            "excel_policy": (
                "Shared run metadata is stored once per content hash. Q2 fold memberships "
                "are design-level; model-repeat records retain their design references. "
                "Oversized Excel text cells contain explicit sidecar references; no "
                "provenance text is silently truncated."
            ),
        }
    )


def build_provenance_tables(detailed_results):
    """Normalize repeat, split, outer-fold and inner-tuning provenance for Excel."""
    first = next(iter(detailed_results.values()), {})
    meta = first.get("run_metadata", {})
    split_registry = meta.get("split_provenance_by_hash", {})
    design_registry = meta.get("q2_outer_design_by_hash", {})
    repeats, splits, folds, tuning = [], [], [], []
    seen_fold_memberships = set()

    for split_hash, split in split_registry.items():
        for role, key in (("Train", "train_sample_ids"), ("Test", "test_sample_ids")):
            for local_index, source_row in enumerate(split.get(key, [])):
                splits.append(
                    {
                        "Split_SHA256": split_hash,
                        "Repeat_Zero_Based_From_First_Use": split.get(
                            "repeat_index_zero_based"
                        ),
                        "Repeat_Seed_From_First_Use": split.get("repeat_seed"),
                        "Role": role,
                        "Role_Local_Index_Zero_Based": local_index,
                        "Original_Source_Row_Zero_Based": source_row,
                    }
                )

    for model_name, res in detailed_results.items():
        deployment = res.get("deployment_tuning_provenance", {})
        if deployment:
            tuning.append(
                {
                    "Model": model_name,
                    "Repeat_Zero_Based": res.get("representative_repeat_index_zero_based"),
                    "Scope": "representative_deployment_fit",
                    "Outer_Fold": None,
                    "Selected_Features_JSON": json.dumps(
                        [str(value) for value in res.get("feature_names", [])],
                        ensure_ascii=False,
                    ),
                    "N_Selected_Features": len(res.get("feature_names", [])),
                    "Chosen_Alpha": res.get("chosen_alpha"),
                    "Chosen_N_Components_Or_K": res.get("chosen_n_components"),
                    "Actual_Fitted_N_Components": res.get("actual_fitted_n_components"),
                    "Chosen_Tree_JSON": json.dumps(
                        _json_safe(res.get("chosen_tree")), ensure_ascii=False
                    ),
                    "Feature_Selection_Status": res.get("feature_selection_status"),
                    "Feature_Selection_Applied": res.get("feature_selection_applied"),
                    "Optimized_Model_Provenance_JSON": json.dumps(
                        _json_safe(res.get("optimized_model_provenance", {})),
                        ensure_ascii=False,
                    ),
                    "Tuning_JSON": json.dumps(_json_safe(deployment), ensure_ascii=False),
                }
            )
        for repeat in res.get("repeat_provenance", []):
            rep = repeat.get("repeat_index_zero_based")
            split_hash = repeat.get("split_provenance_ref", repeat.get("split_sha256"))
            q2 = repeat.get("q2", {})
            design_hash = q2.get("outer_design_sha256")
            row = {
                "Model": model_name,
                "Repeat_Zero_Based": rep,
                "Repeat_Seed": repeat.get("repeat_seed"),
                "Split_SHA256": split_hash,
                "Q2_Outer_Design_SHA256": design_hash,
                "Q2_Requested_Outer_Folds": q2.get("requested_outer_folds"),
                "Q2_Actual_Outer_Folds": q2.get("actual_outer_folds"),
                "Q2_Status": q2.get("status"),
                "Q2_All_Rows_Predicted_Exactly_Once": q2.get(
                    "all_rows_predicted_exactly_once"
                ),
                "Is_Representative_Repeat": rep
                == res.get("representative_repeat_index_zero_based"),
                "Adjusted_R2_Model_df": repeat.get("adjusted_r2_model_df"),
                "Adjusted_R2_Residual_df": repeat.get("adjusted_r2_residual_df"),
                "Adjusted_R2_Proxy_Type": repeat.get("adjusted_r2_proxy_type"),
                "Adjusted_R2_Coefficient_Floor": repeat.get(
                    "adjusted_r2_coefficient_floor"
                ),
                "OLS_Effective_Design_Rank": repeat.get("ols_effective_design_rank"),
                "Fitted_Predictor_Count": repeat.get("fitted_predictor_count"),
            }
            for metric in _REPEAT_METRICS:
                row[f"{metric}_value"] = repeat.get("metrics", {}).get(metric)
            repeats.append(row)

            design = design_registry.get(design_hash, {})
            compact_by_fold = {
                fold.get("fold"): fold for fold in q2.get("outer_folds", [])
            }
            split_train = split_registry.get(split_hash, {}).get("train_sample_ids", [])
            for fold in design.get("outer_folds", []):
                fold_no = fold.get("fold")
                compact = compact_by_fold.get(fold_no, {})
                tuning.append(
                    {
                        "Model": model_name,
                        "Repeat_Zero_Based": rep,
                        "Scope": "nested_Q2_outer_training_fit",
                        "Outer_Fold": fold_no,
                        "Outer_Fold_Seed": fold.get("seed"),
                        "Q2_Outer_Design_SHA256": design_hash,
                        "Selected_Features_JSON": json.dumps(
                            [str(value) for value in compact.get("selected_feature_names", [])],
                            ensure_ascii=False,
                        ),
                        "N_Selected_Features": len(compact.get("selected_feature_names", [])),
                        "Chosen_Alpha": compact.get("chosen_alpha"),
                        "Chosen_N_Components_Or_K": compact.get("chosen_n_components"),
                        "Actual_Fitted_N_Components": compact.get("actual_fitted_n_components"),
                        "Chosen_Tree_JSON": json.dumps(
                            _json_safe(compact.get("chosen_tree")), ensure_ascii=False
                        ),
                        "Feature_Selection_Status": compact.get("feature_selection_status"),
                        "Feature_Selection_Applied": compact.get("feature_selection_applied"),
                        "Optimized_Model_Provenance_JSON": json.dumps(
                            _json_safe(compact.get("optimized_model_provenance", {})),
                            ensure_ascii=False,
                        ),
                        "Tuning_JSON": json.dumps(
                            _json_safe(compact.get("inner_tuning", {})), ensure_ascii=False
                        ),
                    }
                )
                for role, key in (
                    ("Outer_Train", "train_local_indices"),
                    ("Outer_Validation", "validation_local_indices"),
                ):
                    for local_index in fold.get(key, []):
                        source_row = (
                            split_train[local_index]
                            if 0 <= local_index < len(split_train)
                            else None
                        )
                        membership = {
                            "Repeat_Zero_Based": rep,
                            "Q2_Outer_Design_SHA256": design_hash,
                            "Outer_Fold": fold_no,
                            "Outer_Fold_Seed": fold.get("seed"),
                            "Role": role,
                            "Training_Set_Local_Index_Zero_Based": local_index,
                            "Original_Source_Row_Zero_Based": source_row,
                            "Split_SHA256": split_hash,
                        }
                        membership_key = tuple(membership.items())
                        if membership_key not in seen_fold_memberships:
                            seen_fold_memberships.add(membership_key)
                            folds.append(membership)
    return {
        "Repeat_Provenance": repeats,
        "Split_Membership": splits,
        "Q2_Fold_Membership": folds,
        "Inner_Tuning": tuning,
    }


def _safe_excel_sheet_name(name, existing=()):
    """Return a legal, nonempty, case-insensitively unique Excel sheet title."""
    base = re.sub(r"[\[\]:*?/\\]", "_", str(name)).strip().strip("'")
    base = (base or "Sheet")[:31].rstrip("'") or "Sheet"
    used = {str(value).casefold() for value in existing}
    candidate = base
    suffix_number = 2
    while candidate.casefold() in used:
        suffix = f"_{suffix_number}"
        candidate = base[: 31 - len(suffix)] + suffix
        suffix_number += 1
    return candidate


def _write_excel_table(frame, writer, sheet_name):
    """Write a legal sheet and register every oversized value losslessly."""
    sheet_name = _safe_excel_sheet_name(sheet_name, getattr(writer, "sheets", {}))
    safe = frame.copy()
    registry = getattr(writer, "_rap_excel_overflow_cells", None)
    if registry is None:
        registry = []
        writer._rap_excel_overflow_cells = registry
    for column in safe.columns:
        for row_index, value in safe[column].items():
            if isinstance(value, str) and len(value) > _EXCEL_CELL_TEXT_LIMIT:
                cell_id = f"CELL_{len(registry) + 1:05d}"
                digest = hashlib.sha256(value.encode("utf-8")).hexdigest()
                registry.append({
                    "cell_id": cell_id,
                    "sheet": str(sheet_name),
                    "row_label": str(row_index),
                    "excel_row_one_based": None,
                    "column": str(column),
                    "character_count": int(len(value)),
                    "utf8_sha256": digest,
                    "value": value,
                })
                # DataFrame position is stable here; Excel row adds the header.
                registry[-1]["excel_row_one_based"] = int(safe.index.get_loc(row_index)) + 2
                safe.at[row_index, column] = (
                    f"[Full value in companion overflow JSON: {cell_id}; "
                    f"UTF8-SHA256={digest}; characters={len(value)}]"
                )
    safe.to_excel(writer, sheet_name=sheet_name, index=False)


def _excel_overflow_sidecar(writer, workbook_path):
    """Return a strict, content-complete companion payload for an Excel writer."""
    cells = list(getattr(writer, "_rap_excel_overflow_cells", []))
    workbook_path = Path(workbook_path)
    return {
        "format": "RAP_EXCEL_OVERFLOW_1",
        "application_version": APP_VERSION,
        "workbook_name": workbook_path.name,
        "workbook_sha256": hashlib.sha256(workbook_path.read_bytes()).hexdigest(),
        "overflow_cell_count": len(cells),
        "lossless": True,
        "cells": cells,
    }


def _save_excel_overflow_sidecar(writer, workbook_path):
    sidecar_path = Path(workbook_path).with_suffix(".overflow.json")
    sidecar_path.write_text(
        json.dumps(
            _excel_overflow_sidecar(writer, workbook_path),
            ensure_ascii=False,
            indent=2,
            allow_nan=False,
        ),
        encoding="utf-8",
    )
    return sidecar_path


def representative_repeat_metrics(res):
    """Return metrics from the same repeat that supplies predictions and equations."""
    representative = res.get("representative_metrics")
    if representative is None:
        # Compatibility for synthetic/legacy single-repeat result dictionaries.
        representative = {key: res.get(key) for key in _REPEAT_METRICS}
    missing = [key for key in ("r2_ext", "rmsep", "ccc_ext") if key not in representative]
    if missing:
        raise ValueError(f"Representative repeat metrics are incomplete: {missing}")
    return representative


def representative_repeat_seed(res):
    """Use the recorded seed; never infer it from the normal default sequence."""
    seed = res.get("representative_repeat_seed")
    return "not recorded" if seed is None else str(seed)


def representative_repeat_scope(res, suffix=""):
    return (
        "Prespecified first completed repeat "
        f"(seed {representative_repeat_seed(res)}){suffix}"
    )


def representative_plot_note(res, points_and_stats=True):
    """Single GUI wording contract for every multi-repeat plot view."""
    subject = "points & stats" if points_and_stats else "points"
    return (
        f"\n(Note: {subject} from the prespecified representative repeat, "
        f"seed {representative_repeat_seed(res)};\n table shows averages across repeats.)"
    )


def representative_prediction_provenance(res):
    """Identify the exact repeat supplying exported calibration/validation rows."""
    index = res.get("representative_repeat_index_zero_based")
    split = res.get("representative_split_sha256") or "not recorded"
    return (
        "Prespecified first completed representative repeat; selected without metric "
        f"inspection; zero-based index {index if index is not None else 'not recorded'}; "
        f"seed {representative_repeat_seed(res)}; split SHA256 {split}"
    )


def external_best_selection_status(res):
    status = res.get("external_best_selection_status")
    if status:
        return str(status)
    return (
        "selected_maximum_finite_external_r2"
        if np.isfinite(_metric_float(res.get("best_r2_ext")))
        else "undefined_no_finite_external_r2"
    )


def external_best_gt_record(res):
    record = res.get("external_best_gt")
    if isinstance(record, dict):
        return record
    if external_best_selection_status(res) == "undefined_no_finite_external_r2":
        return _undefined_gt("No repeat has a finite external R² for external-best selection.")
    return res.get("gt") or _undefined_gt("External-best GT provenance was not recorded.")


def external_best_r2_summary_fields(res):
    """Exploratory fields from one maximum-R² repeat, or explicit Undefined state."""
    selected = external_best_selection_status(res) == "selected_maximum_finite_external_r2"
    external_best_gt = external_best_gt_record(res)
    return {
        "R2_External_Best_R2_Repeat": res.get("best_r2_ext", float("nan")) if selected else float("nan"),
        "RMSEP_External_Best_R2_Repeat": res.get("best_rmsep", float("nan")) if selected else float("nan"),
        "CCC_External_Best_R2_Repeat": res.get("best_ccc_ext", float("nan")) if selected else float("nan"),
        "RPD_External_Best_R2_Repeat": res.get("best_rpd_ext", float("nan")) if selected else float("nan"),
        "GT_Status_External_Best_R2_Repeat": gt_status(external_best_gt),
        "GT_External_Best_R2_Repeat_Undefined_Reason": external_best_gt.get("reason", ""),
    }


def build_summary_rows(detailed_results):
    """Pure summary rows with per-metric finite and completed-repeat accounting."""
    out = []
    metrics = _REPEAT_METRICS
    for name, res in detailed_results.items():
        gt = res["gt"]
        quality = summarize_predictive_quality(res)
        row = {
            "Model": name,
            "Overall_Averaged_Quality_Symbol": quality["symbol"],
            "Overall_Averaged_Quality_Status": quality["status"],
            "Overall_Averaged_Quality_Reasons": "; ".join(quality["reasons"]),
            "Preprocessing": res["preprocessing"],
            "N_Repeats_Requested": res.get("n_repeats_requested", res.get("n_repeats", 1)),
            "N_Repeats_Completed": res.get("n_repeats_completed", res.get("n_repeats", 1)),
            "N_Repeats": res.get("n_repeats", 1),
            "Representative_Repeat_Zero_Based": res.get("representative_repeat_index_zero_based"),
            "Representative_Split_SHA256": res.get("representative_split_sha256"),
            "Representative_Selection_Policy": res.get("representative_selection_policy"),
            "External_Best_Repeat_Zero_Based": res.get("external_best_repeat_index_zero_based"),
            "External_Best_Repeat_Seed": res.get("external_best_repeat_seed"),
            "External_Best_Split_SHA256": res.get("external_best_split_sha256"),
            "External_Best_Selection_Status": external_best_selection_status(res),
            "External_Best_Selection_Role": res.get("external_best_selection_role"),
            "Observations_n": res["n_obs"],
            "Active_Variables_p": res["p_vars"],
            "Fitted_Predictor_Count": res.get("fitted_predictor_count", res["p_vars"]),
            "Chosen_n_components_or_k": res.get("chosen_n_components"),
            "Actual_Fitted_n_components": res.get("actual_fitted_n_components"),
            "Actual_n_components_By_Outer_Fold": json.dumps(res.get("actual_fitted_n_components_by_outer_fold", [])),
            "Stepwise_Intercept_Only": res.get("stepwise_intercept_only", False),
            "OLS_Effective_Design_Rank": (
                res.get("effective_rank") if name == "OLS MLR" else None
            ),
            "Adjusted_R2_Model_df": res.get("adjusted_r2_model_df"),
            "Adjusted_R2_Residual_df": res.get("adjusted_r2_residual_df"),
            "Adjusted_R2_Coefficient_Floor": res.get("adjusted_r2_coefficient_floor"),
            "Adjusted_R2_df_Provenance": (
                "Representative repeat; every repeat has its own df/proxy record in "
                "Repeat_Provenance and the JSON sidecar."
            ),
            "R2_Calibration_Avg": res["r2_train"],
            "R2_Train_Std": res.get("r2_train_std", float("nan")),
            "R2_Adjusted_Avg": res["r2_adj"],
            "R2_Adjustment_Basis": res.get(
                "adjusted_r2_proxy_type", "not_recorded"
            ),
            "RMSEC_Avg": res["rmsec"],
            "RMSEC_Std": res.get("rmsec_std", float("nan")),
            "NRMSEC_SD_Avg": res.get("nrmsec_sd"),
            "Q2_CV_Avg": res["q2_cv"],
            "Q2_CV_Std": res.get("q2_cv_std", float("nan")),
            "Actual_Outer_Folds_By_Repeat": json.dumps(res.get("actual_outer_folds_by_repeat", [])),
            "R2_Validation_Avg": res["r2_ext"],
            "R2_Ext_Std": res.get("r2_ext_std", float("nan")),
            "CCC_Validation_Avg": res["ccc_ext"],
            "CCC_Ext_Std": res.get("ccc_ext_std", float("nan")),
            "RMSEP_Avg": res["rmsep"],
            "RMSEP_Std": res.get("rmsep_std", float("nan")),
            "NRMSEP_SD_Avg": res.get("nrmsep_sd"),
            "RPD_Validation_Avg": res["rpd_ext"],
            "RPD_Ext_Std": res.get("rpd_ext_std", float("nan")),
            **external_best_r2_summary_fields(res),
            "GT_Status_Representative": gt_status(gt),
            "GT_Representative_Undefined_Reason": gt.get("reason", ""),
            "Training_Outlier_Diagnostic_State": res.get("outlier_diagnostic_status", {}).get("status"),
            "Training_Outlier_Flags_Combined": res.get("n_outliers"),
            "Training_Outlier_Diagnostic_Summary": res.get("outlier_diagnostic_summary", ""),
        }
        for metric in metrics:
            for count_name in ("n_completed", "n_not_nan", "n_finite"):
                default = res.get("n_repeats_completed", res.get("n_repeats", 1)) if count_name == "n_completed" else None
                row[f"{metric}_{count_name}"] = res.get(f"{metric}_{count_name}", default)
        out.append(row)
    return out


def build_ci_rows(detailed_results, n_boot, bootstrap_func):
    """Pure CI rows from fixed prespecified-representative predictions."""
    rows = []
    for model_name, res in detailed_results.items():
        try:
            representative = representative_repeat_metrics(res)
            ci = bootstrap_func(
                res["y_test"],
                res["y_hat_ext"],
                n_boot=n_boot,
                seed=1234,
                groups=res.get("test_groups"),
            )
            clustered = ci.get("method") == "fixed_prediction_whole_cluster_bootstrap"
            rows.append(
                {
                    "Model": model_name,
                    "n_test": ci["n"],
                    "n_boot": ci["n_boot"],
                    "Bootstrap_Method": ci.get("method"),
                    "N_Groups": ci.get("n_groups"),
                    "Interval_Precision": ci.get("interval_precision"),
                    "Small_Cluster_Warning": ci.get("small_cluster_warning", ""),
                    "R2_Representative": representative["r2_ext"],
                    "R2_CI95_low": ci["r2_low"],
                    "R2_CI95_high": ci["r2_high"],
                    "R2_Bootstrap_Excluded_Constant_y": ci.get(
                        "excluded_constant_r2", 0
                    ),
                    "RMSEP_Representative": representative["rmsep"],
                    "RMSEP_CI95_low": ci["rmse_low"],
                    "RMSEP_CI95_high": ci["rmse_high"],
                    "CCC_Representative": representative["ccc_ext"],
                    "CCC_CI95_low": ci["ccc_low"],
                    "CCC_CI95_high": ci["ccc_high"],
                    "CCC_Bootstrap_Excluded_Undefined": ci.get(
                        "excluded_undefined_ccc", 0
                    ),
                    "Interpretation": (
                        "Fixed-prediction whole-cluster bootstrap; groups resampled with replacement; "
                        "excludes fitting and model-selection uncertainty."
                        if clustered
                        else "Fixed-prediction row-pair bootstrap; requires exchangeable independent rows; "
                        "excludes fitting and model-selection uncertainty."
                    ),
                    "Selection_note": representative_repeat_scope(
                        res,
                        ", selected without metric inspection; intervals still exclude fitting/model-selection uncertainty and do not create independent validation",
                    ),
                }
            )
        except (ValueError, TypeError, FloatingPointError) as ci_error:
            rows.append({"Model": model_name, "Error": str(ci_error)})
    return rows


def format_equation_or_summary(name, res, linear_models=None):
    """Single equation/summary formatter shared by GUI and workbook exports."""
    linear_models = _LINEAR_MODELS if linear_models is None else linear_models
    intercept = res.get("intercept", float("nan"))
    feat_names = res.get("feature_names", [])
    coefs = res.get("coefficients", [])
    is_linear = name in linear_models
    if is_linear:
        eq_parts = [f"{intercept:+.10g}"] + [
            f"{c:+.10g}*({f})"
            for f, c in zip(feat_names, coefs)
            if np.isfinite(c) and c != 0.0
        ]
        return "y = " + " ".join(eq_parts), "Linear equation", intercept
    if (
        coefs is not None
        and len(coefs) > 0
        and np.any(np.abs(coefs) > 1e-6)
        and any(x in name for x in ("Random Forest", "Extra Trees", "Gradient Boosting"))
    ):
        top_idx = np.argsort(np.abs(coefs))[-min(10, len(coefs)) :][::-1]
        imp_parts = [
            f"{feat_names[i]}: {coefs[i]:.4f}"
            for i in top_idx
            if abs(coefs[i]) > 1e-6
        ]
        full_eq = (
            "Non-linear model (no closed-form equation). Top feature importances: "
            + "; ".join(imp_parts)
        )
    else:
        full_eq = (
            "Non-linear model (no closed-form equation). "
            "See Feature_Importances sheet or SHAP for interpretation."
        )
    return full_eq, "Non-linear (importances / note)", None


def _statistical_check_row(
    model, group, statistic, value, reference, symbol, status, scope, rule_type, note
):
    """Common schema shared by the equation-tab display and Excel export."""
    return {
        "Model": model,
        "Group": group,
        "Statistic": statistic,
        "Value": value,
        "Reference_or_Accepted_Range": reference,
        "Symbol": symbol,
        "Status": status,
        "Scope": scope,
        "Rule_Type": rule_type,
        "Interpretation": note,
    }


QUALITY_REFERENCE_DOIS = {
    "r2": "10.7717/peerj-cs.623",
    "gt": "10.1016/S1093-3263(01)00123-1",
    "q2_screen": "10.1002/qsar.200390007",
    "ccc_screen": "10.1021/ci300084j",
    "ccc_limits": "10.1016/j.ecoinf.2024.102820",
}


def _metric_float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return float("nan")


def _configured_error_tolerance(res, key):
    value = res.get(key)
    if value is None:
        value = res.get("ui_snapshot", {}).get(key)
    value = _metric_float(value)
    return value if np.isfinite(value) and value >= 0 else None


def _quality_baseline_state(q2, r2, ccc, rmsep, tolerance):
    failures, warnings = [], []
    if (np.isfinite(q2) and q2 > 1.0) or (np.isfinite(r2) and r2 > 1.0):
        return {"symbol": "✗", "status": "Invalid mathematical domain", "reasons": ["Q²/R² above one is computationally invalid for these definitions."]}, failures, warnings
    for label, value in (("Q²_CV", q2), ("R²_Ext", r2)):
        if np.isfinite(value) and value < 0:
            failures.append(f"{label} < 0: worse than the mean-based baseline")
        elif np.isfinite(value) and value == 0:
            failures.append(f"{label} = 0: no improvement over the mean-based baseline")
    if np.isfinite(ccc) and ccc < 0:
        failures.append("CCC < 0: discordant validation predictions")
    if tolerance is not None and np.isfinite(rmsep) and rmsep > tolerance:
        failures.append(f"RMSEP exceeds the user tolerance ({rmsep:g} > {tolerance:g})")
    if not np.isfinite(q2):
        warnings.append("Q²_CV is undefined")
    if not np.isfinite(r2):
        warnings.append("R²_Ext is undefined")
    return None, failures, warnings


def _quality_screening_state(q2, r2, ccc, tolerance):
    warnings = []
    if q2 < 0.5:
        warnings.append("Q²_CV < 0.5 QSAR screening convention")
    if r2 <= 0.6:
        warnings.append("R²_Ext ≤ 0.6 GT/QSAR screening convention")
    if np.isfinite(ccc) and ccc < 0.85:
        warnings.append("CCC < 0.85 optional QSAR agreement benchmark")
    elif not np.isfinite(ccc):
        warnings.append("CCC is undefined")
    application_note = (
        "Application-level RMSEP acceptance was not assessed because no response-unit tolerance was supplied."
        if tolerance is None else "The supplied application-specific RMSEP tolerance was met."
    )
    return warnings, application_note


def summarize_predictive_quality(res):
    """Headline averaged-validation screen; representative GT cannot override it."""
    q2, r2 = _metric_float(res.get("q2_cv")), _metric_float(res.get("r2_ext"))
    ccc, rmsep = _metric_float(res.get("ccc_ext")), _metric_float(res.get("rmsep"))
    tolerance = _configured_error_tolerance(res, "rmsep_tolerance")
    early, failures, warnings = _quality_baseline_state(q2, r2, ccc, rmsep, tolerance)
    if early is not None:
        return early
    if failures:
        return {"symbol": "✗", "status": "Fail — averaged predictive quality", "reasons": failures + warnings}
    if warnings:
        return {"symbol": "—", "status": "Undefined — incomplete averaged evidence", "reasons": warnings}
    warnings, application_note = _quality_screening_state(q2, r2, ccc, tolerance)
    if warnings:
        return {"symbol": "△", "status": "Check — screening criteria not jointly met", "reasons": warnings + [application_note]}
    return {
        "symbol": "✓", "status": "Acceptable only under the stated screening conventions",
        "reasons": ["Averaged Q²/R² and CCC meet the stated statistical screens; this is not independent proof of validity.", application_note],
    }

def verify_raw_equation_parity(res):
    """Numerically compare the raw-unit equation with stored fitted predictions."""
    coefficients = np.asarray(res.get("coefficients", []), dtype=float).ravel()
    features = list(res.get("feature_names", []))
    intercept = _metric_float(res.get("intercept"))
    structure_valid = (
        len(coefficients) == len(features)
        and np.all(np.isfinite(coefficients))
        and np.isfinite(intercept)
    )
    result = {
        "structure_valid": bool(structure_valid),
        "status": "unavailable",
        "max_abs_error": float("nan"),
        "prediction_scale": float("nan"),
        "tolerance": float("nan"),
        "n_compared": 0,
        "reason": "",
    }
    if not structure_valid:
        result.update(status="invalid_structure", reason="Nonfinite or misaligned raw-unit equation.")
        return result
    try:
        X = np.asarray(res["X_train_base"], dtype=float)
        stored = np.asarray(res["y_hat_train"], dtype=float).ravel()
        base_names = [str(v) for v in res["base_feature_names"]]
        indices = [base_names.index(str(feature)) for feature in features]
        if X.ndim != 2 or len(stored) != X.shape[0] or X.shape[1] != len(base_names):
            raise ValueError("Raw feature matrix and stored predictions are not aligned.")
        equation_prediction = intercept + X[:, indices] @ coefficients
        if not np.all(np.isfinite(equation_prediction)) or not np.all(np.isfinite(stored)):
            raise ValueError("Nonfinite equation or stored predictions.")
        errors = np.abs(equation_prediction - stored)
        scale = max(1.0, float(np.max(np.abs(stored))) if len(stored) else 1.0)
        tolerance = 1e-10 * scale + 1e-8 * np.max(np.abs(stored))
        max_error = float(np.max(errors)) if len(errors) else float("nan")
        passed = bool(np.allclose(equation_prediction, stored, rtol=1e-8, atol=1e-10 * scale))
        result.update(
            status="pass" if passed else "fail",
            max_abs_error=max_error,
            prediction_scale=scale,
            tolerance=float(tolerance),
            n_compared=int(len(stored)),
            reason="" if passed else "Raw-equation predictions differ from stored model predictions.",
        )
    except (KeyError, ValueError, TypeError, IndexError, FloatingPointError) as exc:
        result["reason"] = str(exc)
    return result


def assess_validation_independence(X_train, X_test, y_train=None, y_test=None,
                                   train_group_labels=None, test_group_labels=None):
    """Detect exact row/group overlap; absence of overlap is not proof of independence."""
    X_train = np.asarray(X_train, dtype=float)
    X_test = np.asarray(X_test, dtype=float)
    result = {
        "train_duplicate_paired_rows": 0,
        "test_duplicate_paired_rows": 0,
        "cross_feature_row_matches": 0,
        "cross_paired_row_matches": 0,
        "shared_group_labels": [],
        "warnings": [],
    }

    def duplicate_count(X, y):
        if y is None:
            values = X
        else:
            values = np.column_stack([X, np.asarray(y, dtype=float).ravel()])
        if len(values) == 0:
            return 0
        return int(len(values) - len(np.unique(values, axis=0)))

    result["train_duplicate_paired_rows"] = duplicate_count(X_train, y_train)
    result["test_duplicate_paired_rows"] = duplicate_count(X_test, y_test)
    if len(X_train) and len(X_test) and X_train.shape[1] == X_test.shape[1]:
        train_rows = {tuple(row) for row in X_train}
        test_rows = {tuple(row) for row in X_test}
        result["cross_feature_row_matches"] = int(len(train_rows & test_rows))
        if y_train is not None and y_test is not None:
            train_pairs = {tuple(row) for row in np.column_stack([X_train, np.asarray(y_train).ravel()])}
            test_pairs = {tuple(row) for row in np.column_stack([X_test, np.asarray(y_test).ravel()])}
            result["cross_paired_row_matches"] = int(len(train_pairs & test_pairs))
    if train_group_labels is not None and test_group_labels is not None:
        shared = set(map(str, np.asarray(train_group_labels, dtype=object).ravel())) & set(
            map(str, np.asarray(test_group_labels, dtype=object).ravel())
        )
        result["shared_group_labels"] = sorted(shared)
    if result["shared_group_labels"]:
        result["warnings"].append("Calibration and validation group labels overlap; this is not group-disjoint external validation.")
    if result["cross_paired_row_matches"]:
        result["warnings"].append("Exact calibration/validation X+y row matches were detected; independence and leakage require investigation.")
    elif result["cross_feature_row_matches"]:
        result["warnings"].append("Exact calibration/validation feature-row matches were detected; verify sample independence.")
    if result["train_duplicate_paired_rows"] or result["test_duplicate_paired_rows"]:
        result["warnings"].append("Duplicate X+y rows reduce the effective independent sample size and can distort validation.")
    return result


def _add_overall_and_performance_checks(name, res, add, averaged_scope):
    overall = summarize_predictive_quality(res)
    add(
        "Overall predictive screening (averaged)", "Overall averaged predictive quality",
        overall["status"], "Averaged Q²/R² baseline checks take precedence over representative-repeat GT",
        overall["symbol"], overall["status"], averaged_scope,
        "Hierarchical baseline-skill and sourced screening summary",
        "; ".join(overall["reasons"]),
    )

    def add_r2(key, label, external=False):
        value = _metric_float(res.get(key))
        reference = (
            "Fail if R² ≤ 0; GT/QSAR screen: R²_Ext > 0.6 (Golbraikh & Tropsha, 2002)"
            if external else
            "Fail if Q² ≤ 0; Q² ≥ 0.5 is a QSAR screening convention (Tropsha et al., 2003), not a universal law"
            if key == "q2_cv" else "R² ≤ 1; R² ≤ 0 means no improvement over the calibration mean"
        )
        if np.isnan(value) or np.isinf(value):
            symbol, status = "—", "Undefined"
        elif value > 1.0:
            symbol, status = "✗", "Invalid mathematical domain"
        elif value <= 0.0:
            symbol, status = "✗", "Fail — no baseline predictive skill" if key != "r2_train" else "Fail — no calibration baseline skill"
        elif external and value <= 0.6:
            symbol, status = "△", "Weak / below GT external-R² screen"
        elif key == "q2_cv" and value < 0.5:
            symbol, status = "△", "Weak / below QSAR Q² screening convention"
        elif external or key == "q2_cv":
            symbol, status = "✓", "Pass — stated screening convention only"
        else:
            symbol, status = "△", "Positive calibration fit; not validation quality"
        add(
            "Averaged performance", label, value, reference, symbol, status, averaged_scope,
            "Mean-baseline skill plus explicitly sourced screening convention",
            "Chicco et al. (2021), DOI 10.7717/peerj-cs.623: negative R² is worse than the horizontal mean model; zero gives no baseline improvement. Screening thresholds do not prove scientific validity.",
        )

    add_r2("r2_train", "R²_Train")
    value = _metric_float(res.get("r2_adj"))
    if np.isnan(value) or np.isinf(value):
        symbol, status = "—", "Undefined"
    elif value > 1.0:
        symbol, status = "✗", "Invalid mathematical domain"
    elif value < 0:
        symbol, status = "△", "Poor adjusted calibration fit / df penalty"
    else:
        symbol, status = "△", "Descriptive calibration fit only"
    add(
        "Averaged performance", "Adjusted_R²", value,
        "Adjusted R² ≤ 1; no universal predictive-quality cutoff", symbol, status,
        averaged_scope, "Calibration fit and degrees-of-freedom diagnostic",
        "Adjusted R² can be negative because of its df penalty; it is not an external baseline-skill test and is a proxy for non-OLS models.",
    )

    def add_error(key, label, tolerance_key):
        value = _metric_float(res.get(key))
        tolerance = _configured_error_tolerance(res, tolerance_key)
        reference = (
            f"{label} ≥ 0; user application tolerance ≤ {tolerance:g} response units"
            if tolerance is not None else
            f"{label} ≥ 0; enter an application-specific tolerance in response units"
        )
        if np.isnan(value) or np.isinf(value):
            symbol, status = "—", "Undefined"
        elif value < 0:
            symbol, status = "✗", "Invalid mathematical domain"
        elif tolerance is not None:
            passed = value <= tolerance
            symbol, status = ("✓", "Pass — user application tolerance") if passed else ("✗", "Fail — user application tolerance")
        else:
            symbol, status = "△", "Descriptive; application tolerance required"
        add(
            "Averaged performance", label, value, reference, symbol, status, averaged_scope,
            "Response-unit error and configurable application acceptance",
            "RMSE has response units and depends on dataset scale; an isolated value has no universal acceptance cutoff (Chicco et al., 2021).",
        )

    def add_normalized_error(key, label):
        value = _metric_float(res.get(key))
        if np.isnan(value) or np.isinf(value):
            symbol, status = "—", "Undefined"
        elif value < 0:
            symbol, status = "✗", "Invalid mathematical domain"
        elif value < 1:
            symbol, status = "△", "Error below target sample SD; descriptive context"
        else:
            symbol, status = "△", "Error at/above target sample SD; weak context"
        add(
            "Averaged performance", label, value,
            "Mean per-repeat RMSE/sample SD; <1 is descriptive scale context, not a universal acceptance rule",
            symbol, status, averaged_scope, "Normalized response-scale error diagnostic",
            "This ratio removes response units but remains dataset- and variance-dependent; it complements rather than replaces R² and an application tolerance.",
        )

    add_error("rmsec", "RMSEC", "rmsec_tolerance")
    add_normalized_error("nrmsec_sd", "NRMSEC/SD")
    add_r2("q2_cv", "Q²_CV")
    add_r2("r2_ext", "R²_Ext", external=True)
    add_error("rmsep", "RMSEP", "rmsep_tolerance")
    add_normalized_error("nrmsep_sd", "NRMSEP/SD")

    value = _metric_float(res.get("ccc_ext"))
    if np.isnan(value) or np.isinf(value):
        symbol, status = "—", "Undefined"
    elif not -1.0 <= value <= 1.0:
        symbol, status = "✗", "Invalid mathematical domain"
    elif value < 0:
        symbol, status = "✗", "Fail — negative validation concordance"
    elif value < 0.85:
        symbol, status = "△", "Below optional QSAR CCC screening benchmark"
    else:
        symbol, status = "✓", "Pass — optional QSAR CCC screening benchmark"
    add(
        "Averaged performance", "CCC", value,
        "−1 ≤ CCC ≤ 1; optional QSAR benchmark CCC ≥ 0.85 (Chirico & Gramatica, 2012)",
        symbol, status, averaged_scope, "Agreement descriptive statistic plus domain-specific screen",
        "The 0.85 proposal is QSAR-specific and was not a universal law. CCC must not stand alone; fixed excellent/poor labels can mislead (Wadoux & Minasny, 2024, DOI 10.1016/j.ecoinf.2024.102820).",
    )

    value = _metric_float(res.get("rpd_ext"))
    if np.isnan(value) or (np.isinf(value) and value < 0):
        symbol, status = "—", "Undefined"
    elif value < 0:
        symbol, status = "✗", "Invalid mathematical domain"
    elif np.isposinf(value):
        symbol, status = "△", "Zero-RMSE limit; inspect precision and leakage"
    elif value < 1.0:
        symbol, status = "△", "Weak error/SD context"
    elif value < 2.0:
        symbol, status = "△", "Limited; context-dependent heuristic"
    elif value < 3.0:
        symbol, status = "✓", "Useful only under soil/NIR-style heuristic bands"
    else:
        symbol, status = "✓", "Strong only under soil/NIR-style heuristic bands"
    add(
        "Averaged performance", "RPD", value,
        "RPD ≥ 0; optional context-dependent bands: <2 limited, 2–3 useful, ≥3 strong",
        symbol, status, averaged_scope, "SD/RMSE ratio with domain-specific heuristic bands",
        "RPD = sample SD/RMSE. These bands originate in soil/NIR-style applications and are not universal biological acceptance criteria; compare only within a compatible dataset and response context.",
    )



def _add_independence_check(res, add, representative_scope):
    independence = res.get("independence_diagnostics")
    if not independence:
        symbol, status, value, note = "—", "Not recorded", "Unavailable", "No independence diagnostic was stored for this result."
    else:
        shared = independence.get("shared_group_labels", [])
        cross_pairs = int(independence.get("cross_paired_row_matches", 0))
        cross_features = int(independence.get("cross_feature_row_matches", 0))
        duplicates = int(independence.get("train_duplicate_paired_rows", 0)) + int(independence.get("test_duplicate_paired_rows", 0))
        value = f"shared groups={len(shared)}; paired matches={cross_pairs}; feature matches={cross_features}; duplicate rows={duplicates}"
        if shared or cross_pairs:
            symbol, status = "✗", "Fail — validation independence concern"
        elif cross_features or duplicates:
            symbol, status = "△", "Check — duplicate/feature-overlap warning"
        else:
            symbol, status = "✓", "No exact overlap detected; independence not proven"
        note = " ".join(independence.get("warnings", [])) or "Exact-row/group checks are necessary diagnostics, not proof of experimental independence."
    add(
        "Validation design", "Calibration/validation independence", value,
        "Required: no shared groups or duplicated observations across a claimed independent validation",
        symbol, status, representative_scope, "Exact-row, duplicate and group-overlap diagnostic",
        note,
    )



def _add_gt_checks(res, add, representative_scope):
    def add_gt(statistic, key, reference, predicate):
        gt = res.get("gt", {})
        value = _metric_float(gt.get(key))
        if not np.isfinite(value) or gt_status(gt) == "Undefined":
            symbol, status = "—", "Undefined"
        else:
            passed = bool(predicate(value))
            symbol, status = ("✓", "Pass") if passed else ("✗", "Fail")
        add(
            "Golbraikh–Tropsha acceptance rules", statistic, value, reference, symbol, status,
            representative_scope, "Classic convention-based GT component",
            "Secondary representative-repeat screen; it cannot override failed or weak averaged Q²/R². GT is not independent proof of validity (Golbraikh & Tropsha, 2002).",
        )

    add_gt("GT External R²", "r2", "Accepted: R² > 0.6", lambda v: v > 0.6)
    add_gt("GT |R²−R₀²|", "diff_r2_abs", "Accepted: |R²−R₀²| < 0.1", lambda v: v < 0.1)
    add_gt("GT |R²−R₀′²|", "diff_r2_prime_abs", "Accepted: |R²−R₀′²| < 0.1", lambda v: v < 0.1)
    add_gt("GT k", "k", "Accepted: 0.85 ≤ k ≤ 1.15", lambda v: 0.85 <= v <= 1.15)
    add_gt("GT k′", "k_prime", "Accepted: 0.85 ≤ k′ ≤ 1.15", lambda v: 0.85 <= v <= 1.15)
    for key, label in (("diff_r2_rel", "GT relative |R²−R₀²|"), ("diff_r2_prime_rel", "GT relative |R²−R₀′²|")):
        value = _metric_float(res.get("gt", {}).get(key))
        valid = np.isfinite(value) and value >= 0
        add(
            "Golbraikh–Tropsha descriptive values", label, value, "Relative difference ≥ 0",
            "✓" if valid else ("—" if not np.isfinite(value) else "✗"),
            "Valid domain; descriptive" if valid else ("Undefined" if not np.isfinite(value) else "Invalid mathematical domain"),
            representative_scope, "Mathematical domain only", "No additional acceptance cutoff is assigned to relative GT differences.",
        )



def _add_grid_membership_check(res, add, representative_scope, policy, searches):
    if not searches or policy not in {"components", "alpha", "svr_C", "gpr_length", "k", "mlp_alpha"}:
        return
    chosen = res.get("chosen_n_components") if policy in {"components", "k"} else res.get("chosen_alpha")
    candidates = [float(record["candidate"]) for search in searches for record in search.get("candidate_records", []) if isinstance(record.get("candidate"), (int, float)) and np.isfinite(record["candidate"])]
    if not candidates or chosen is None:
        return
    low, high = min(candidates), max(candidates)
    in_grid = any(np.isclose(float(chosen), value, rtol=1e-12, atol=0.0) for value in candidates)
    parameter = "components/k" if policy in {"components", "k"} else "alpha/C/initial GPR length"
    add(
        "Fitted model parameters", parameter, float(chosen),
        f"Actual candidate grid range [{low:g}, {high:g}]; selected value must be a grid member",
        "✓" if in_grid else "✗", "In evaluated candidate grid" if in_grid else "Outside evaluated candidate grid",
        representative_scope, "Computational tuning-range check; not a scientific acceptance rule",
        searches[0].get("selection_reason", "Training-only tuning.") + " Feature selection/Stepwise/scaling are nested within each inner training fold.",
    )


def _add_component_provenance_check(res, add, representative_scope, policy):
    if policy != "components":
        return
    chosen, actual = res.get("chosen_n_components"), res.get("actual_fitted_n_components")
    consistent = actual is not None and chosen is not None and actual <= chosen
    add(
        "Fitted model parameters", "Selected versus actual fitted components",
        f"selected={chosen}; actual={actual}",
        "Actual fitted components must be recorded after feature/sample caps and must not exceed the selected candidate",
        "✓" if consistent else "✗", "Accurate actual component provenance" if consistent else "Component provenance mismatch",
        representative_scope, "Computational fitted-estimator metadata check",
        "Predictions and adjusted R² use the actual fitted estimator; selected and actual values are reported separately.",
    )


def _add_tree_parameter_check(res, add, representative_scope):
    tree = res.get("chosen_tree")
    if tree is None or len(tree) != 3:
        return
    valid = all(np.isfinite(value) and value >= 1 for value in tree)
    add(
        "Fitted model parameters", "Tree depth / minimum leaf / estimators", str(tuple(tree)),
        "Computational domain: depth ≥ 1, leaf ≥ 1, estimators ≥ 1; no universal optimal range",
        "✓" if valid else "✗", "Valid parameter domain" if valid else "Invalid parameter domain",
        representative_scope, "Computational parameter-domain check",
        "Selected by the recorded training-only tree-tuning policy; this is not a quality cutoff.",
    )


def _add_parameter_checks(res, add, representative_scope):
    deployment = res.get("deployment_tuning_provenance", {})
    policy, searches = deployment.get("policy"), deployment.get("inner_grid_searches", [])
    _add_grid_membership_check(res, add, representative_scope, policy, searches)
    _add_component_provenance_check(res, add, representative_scope, policy)
    _add_tree_parameter_check(res, add, representative_scope)

def _add_equation_checks(name, res, add, representative_scope):
    if name in _LINEAR_MODELS:
        parity = verify_raw_equation_parity(res)
        coefficients = np.asarray(res.get("coefficients", []), dtype=float).ravel()
        structure = parity["structure_valid"]
        add(
            "Equation and coefficients", "Finite raw-unit intercept/coefficients and feature alignment",
            int(len(coefficients)),
            "Required: finite values and coefficient count = retained feature count; no universal sign/magnitude range",
            "✓" if structure else "✗", "Valid equation structure" if structure else "Invalid or undefined equation structure",
            representative_scope, "Computational equation-structure check",
            "Coefficient scientific acceptability depends on units, design and domain knowledge; finite structure alone does not verify predictions.",
        )
        parity_ok = parity["status"] == "pass"
        parity_fail = parity["status"] in {"fail", "invalid_structure"}
        add(
            "Equation and coefficients", "Raw-equation prediction parity", parity["max_abs_error"],
            "Required: intercept + X_raw·coefficients reproduces stored fitted predictions (rtol=1e−8; scale-aware atol)",
            "✓" if parity_ok else ("✗" if parity_fail else "—"),
            "Pass — numerical prediction parity" if parity_ok else ("Fail — equation does not reproduce predictions" if parity_fail else "Unverified — raw matrix/predictions unavailable"),
            representative_scope, "Numerical equation-integrity check",
            f"Compared n={parity['n_compared']}; maximum absolute error={parity['max_abs_error']:.6g}; tolerance≈{parity['tolerance']:.6g}. {parity['reason']}",
        )


def build_statistical_check_rows(name, res):
    """Shared GUI/Excel checks assembled from independent reporting stages."""
    rows = []
    averaged_scope = "Mean across completed repeats; headline predictive evidence"
    representative_scope = representative_repeat_scope(res, "; equation/GT only")

    def add(group, statistic, value, reference, symbol, status, scope, rule_type, note):
        rows.append(_statistical_check_row(
            name, group, statistic, value, reference, symbol, status, scope, rule_type, note
        ))

    _add_overall_and_performance_checks(name, res, add, averaged_scope)
    _add_independence_check(res, add, representative_scope)
    _add_gt_checks(res, add, representative_scope)
    _add_parameter_checks(res, add, representative_scope)
    _add_equation_checks(name, res, add, representative_scope)
    return rows

def format_statistical_checks(rows):
    """Format the shared diagnostic rows for the Regression Equations GUI tab."""
    lines = [
        "STATISTICAL DIAGNOSTICS — averaged predictive quality takes precedence",
        "✓ = stated screen/check pass; △ = weak, descriptive or context-dependent; ✗ = fail/invalid; — = Undefined/unverified.",
        "Negative or zero averaged Q²/R²_Ext fails mean-baseline skill. Representative-repeat GT cannot override it.",
        "QSAR thresholds and RPD bands are labelled conventions, not universal biological laws. Scientific acceptance still requires an appropriate design and domain-specific error requirements.",
    ]
    groups = []
    for row in rows:
        if row["Group"] not in groups:
            groups.append(row["Group"])
    for group in groups:
        lines.append(group.upper() + ":")
        for row in (item for item in rows if item["Group"] == group):
            value = row["Value"]
            if isinstance(value, (float, np.floating)):
                value_text = "Undefined" if np.isnan(value) else f"{value:.6g}"
            else:
                value_text = str(value)
            lines.append(
                f"  {row['Symbol']} {row['Statistic']} = {value_text} | "
                f"{row['Reference_or_Accepted_Range']} | {row['Status']}"
            )
    return "\n".join(lines) + "\n"


def build_equation_rows(detailed_results, linear_models):
    """Pure Model_Equations rows with explicit averaged/representative provenance."""
    rows = []
    for name, res in detailed_results.items():
        full_eq, eq_type, intercept = format_equation_or_summary(
            name, res, linear_models
        )
        is_linear = name in linear_models
        rows.append(
            {
                "Model": name,
                "Preprocessing": res["preprocessing"],
                "Equation_Type": eq_type,
                "Intercept": intercept if is_linear else None,
                "Equation_or_Summary": full_eq,
                "Observations_n": res["n_obs"],
                "Active_Variables_p": res["p_vars"],
                "Adjusted_R2_Model_df": res.get("adjusted_r2_model_df"),
                "Adjusted_R2_Residual_df": res.get("adjusted_r2_residual_df"),
                "Adjusted_R2_Proxy_Type": res.get("adjusted_r2_proxy_type"),
                "Fitted_Predictor_Count": res.get(
                    "fitted_predictor_count", res["p_vars"]
                ),
                "Chosen_n_components_or_k": res.get("chosen_n_components"),
                "Actual_Fitted_n_components": res.get("actual_fitted_n_components"),
                "Actual_n_components_By_Outer_Fold": json.dumps(
                    res.get("actual_fitted_n_components_by_outer_fold", []),
                    separators=(",", ":"),
                ),
                "Stepwise_Intercept_Only": res.get("stepwise_intercept_only", False),
                "OLS_Effective_Design_Rank": (
                    res.get("effective_rank") if name == "OLS MLR" else None
                ),
                "OLS_Inference_Status": res.get("inference_status"),
                "Std_Error_s": res["std_err"],
                "F_Statistic": res["f_stat"],
                "Metrics_Provenance": "Averaged metrics; equation from prespecified first completed repeat without metric inspection",
                "R2_Train_Avg": res["r2_train"],
                "R2_Validation_Avg": res["r2_ext"],
                "RMSEP_Avg": res["rmsep"],
                "RPD_Validation_Avg": res["rpd_ext"],
                "Equation_Repeat_R2_Validation": res.get("representative_r2_ext"),
                "GT_Status_Representative": gt_status(res["gt"]),
                "GT_Status_Exploratory_External_Best": gt_status(external_best_gt_record(res)),
            }
        )
    return rows


def build_value_rows(detailed_results, split_kind):
    """Pure calibration or validation prediction rows for the prespecified representative repeat."""
    rows = []
    is_cal = split_kind == "calibration"
    y_key, p_key, ids_key = (
        ("y_train", "y_hat_train", "train_sample_ids")
        if is_cal
        else ("y_test", "y_hat_ext", "test_sample_ids")
    )
    for name, res in detailed_results.items():
        group_key = "train_group_labels" if is_cal else "test_group_labels"
        groups = res.get(group_key)
        if groups is None:
            groups = res.get("train_groups" if is_cal else "test_groups")
        if groups is None:
            groups = [""] * len(res[ids_key])
        for idx, (sid, group, yt, yp) in enumerate(
            zip(res[ids_key], groups, res[y_key], res[p_key])
        ):
            rows.append(
                {
                    "Model": name,
                    "Sample_Index": idx,
                    "Sample_ID": sid,
                    "Original_Source_Row_Zero_Based": sid,
                    "Group": group,
                    "Prediction_Provenance": representative_prediction_provenance(res),
                    "Representative_Repeat_Zero_Based": res.get(
                        "representative_repeat_index_zero_based"
                    ),
                    "Representative_Repeat_Seed": res.get("representative_repeat_seed"),
                    "Representative_Split_SHA256": res.get("representative_split_sha256"),
                    (
                        "Original_y_Calibration" if is_cal else "Original_y_Validation"
                    ): yt,
                    (
                        "Predicted_y_Calibration"
                        if is_cal
                        else "Predicted_y_Validation"
                    ): yp,
                    "Residual": yt - yp,
                }
            )
    return rows


def build_group_membership_rows(detailed_results):
    """Model-specific representative-repeat original-row/group mapping."""
    rows = []
    for model_name, res in detailed_results.items():
        meta = res.get("run_metadata", {})
        specifications = [
            (
                "Calibration",
                "train_sample_ids",
                "train_group_labels",
                "train_groups",
                meta.get("group_column"),
                "Train",
            ),
            (
                "Validation",
                "test_sample_ids",
                "test_group_labels",
                "test_groups",
                (
                    meta.get("external_group_column")
                    if meta.get("validation_mode") != "split"
                    else meta.get("group_column")
                ),
                "Test",
            ),
        ]
        for dataset, ids_key, labels_key, codes_key, column, role in specifications:
            labels = res.get(labels_key)
            if labels is None:
                labels = res.get(codes_key)
            if labels is None:
                continue
            for source_row, label in zip(res.get(ids_key, []), labels):
                rows.append(
                    {
                        "Model": model_name,
                        "Representative_Repeat_Zero_Based": res.get(
                            "representative_repeat_index_zero_based"
                        ),
                        "Representative_Repeat_Seed": res.get("representative_repeat_seed"),
                        "Representative_Split_SHA256": res.get("representative_split_sha256"),
                        "Dataset": dataset,
                        "Representative_Split_Role": role,
                        "Original_Source_Row_Zero_Based": int(source_row),
                        "Group_Column": column,
                        "Group": str(label),
                    }
                )
    return rows


def paired_absolute_error_data(r1, r2):
    """Paired row errors or group-mean errors with an explicit analysis unit."""
    ids1 = np.asarray(r1.get("test_sample_ids", []))
    ids2 = np.asarray(r2.get("test_sample_ids", []))
    if not np.array_equal(ids1, ids2) or not np.array_equal(
        np.asarray(r1.get("y_test", [])), np.asarray(r2.get("y_test", []))
    ):
        raise ValueError(
            "Models do not share identical ordered validation observations."
        )
    abs1 = np.abs(np.asarray(r1["y_test"]) - np.asarray(r1["y_hat_ext"]))
    abs2 = np.abs(np.asarray(r2["y_test"]) - np.asarray(r2["y_hat_ext"]))
    groups = r1.get("test_groups")
    groups2 = r2.get("test_groups")
    if groups is not None or groups2 is not None:
        if (
            groups is None
            or groups2 is None
            or not np.array_equal(np.asarray(groups), np.asarray(groups2))
        ):
            raise ValueError("Models do not share identical validation group labels.")
        codes = _group_codes(groups, len(abs1))
        unique = np.unique(codes)
        if len(unique) <= 5:
            raise ValueError(
                f"Grouped Wilcoxon requires more than five validation groups; got {len(unique)}."
            )
        abs1 = np.asarray([np.mean(abs1[codes == code]) for code in unique])
        abs2 = np.asarray([np.mean(abs2[codes == code]) for code in unique])
        return abs1, abs2, "group_mean_absolute_error", len(unique), len(ids1)
    if len(abs1) <= 5:
        raise ValueError("Row-paired Wilcoxon requires more than five observations.")
    return abs1, abs2, "row_absolute_error", len(abs1), len(ids1)


def adjust_pairwise_pvalues(pvalues):
    """Finite-only Bonferroni, Holm and BH adjustment with reference semantics.

    Invalid/nonfinite entries remain NaN and are excluded from the explicitly
    reported completed-test family. Holm uses a forward cumulative maximum over
    ascending p-values; BH uses a reverse cumulative minimum.
    """
    p = np.asarray(pvalues, dtype=float).ravel()
    valid = np.isfinite(p) & (p >= 0.0) & (p <= 1.0)
    out = {
        "bonferroni": np.full(p.shape, np.nan, dtype=float),
        "holm": np.full(p.shape, np.nan, dtype=float),
        "bh": np.full(p.shape, np.nan, dtype=float),
        "valid_mask": valid,
        "n_valid": int(np.sum(valid)),
    }
    indices = np.flatnonzero(valid)
    m = len(indices)
    if m == 0:
        return out
    values = p[indices]
    out["bonferroni"][indices] = np.minimum(1.0, values * m)

    order_local = np.argsort(values, kind="mergesort")
    ordered_indices = indices[order_local]
    sorted_p = values[order_local]
    ranks = np.arange(1, m + 1, dtype=float)

    holm_sorted = np.maximum.accumulate((m - ranks + 1.0) * sorted_p)
    out["holm"][ordered_indices] = np.minimum(1.0, holm_sorted)

    bh_sorted = np.minimum.accumulate((sorted_p * m / ranks)[::-1])[::-1]
    out["bh"][ordered_indices] = np.minimum(1.0, bh_sorted)
    return out


def build_methods_rows(detailed_results, n_boot):
    """Pure Methods sheet rows from stored run metadata (never current widgets)."""
    first = next(iter(detailed_results.values()), {})
    meta0 = first.get("run_metadata", {})
    rows = [
        {"Item": "Run ID", "Value": meta0.get("run_id", "Not recorded")},
        {
            "Item": "Dataset SHA256",
            "Value": meta0.get("data_sha256", "Not recorded"),
        },
        {
            "Item": "Dataset SHA256 display prefix",
            "Value": meta0.get(
                "data_sha256_prefix", str(meta0.get("data_sha256", ""))[:16]
            ),
        },
        {
            "Item": "Versions numpy/pandas/sklearn",
            "Value": f"{meta0.get('numpy_version')}/{meta0.get('pandas_version')}/{meta0.get('sklearn_version')}",
        },
        {"Item": "Preprocessing", "Value": first.get("preprocessing", "Unknown")},
        {"Item": "Feature selection", "Value": first.get("feature_selection", "None")},
        {"Item": "Validation mode", "Value": meta0.get("validation_mode", "unknown")},
        {"Item": "Split algorithm", "Value": meta0.get("split_algorithm", "N/A")},
        {"Item": "Test size", "Value": meta0.get("test_size", "N/A")},
        {
            "Item": "Random split repeats",
            "Value": meta0.get("random_split_repeats", first.get("n_repeats", 1)),
        },
        {"Item": "Extended tree grid", "Value": first.get("extended_tree_grid", first.get("full_nested", False))},
        {"Item": "Speed mode used", "Value": first.get("speed_mode", "Unknown")},
        {"Item": "Requested outer folds", "Value": meta0.get("requested_outer_cv_folds", meta0.get("outer_cv_folds"))},
        {"Item": "Requested inner tuning folds", "Value": meta0.get("requested_inner_tuning_cv_folds", meta0.get("inner_tuning_cv_folds"))},
        {"Item": "Actual outer folds by model", "Value": json.dumps(meta0.get("actual_outer_folds_by_model", {}))},
        {"Item": "Q² method", "Value": first.get("q2_method", "Not recorded")},
        {"Item": "Provenance storage policy", "Value": meta0.get("provenance_storage_policy", "Not recorded")},
        {
            "Item": "External CI bootstrap",
            "Value": f"Fixed-prediction row-pair or whole-cluster bootstrap n_boot={n_boot}, selected from stored validation groups; prespecified representative predictions; fitting/model-choice uncertainty not removed",
        },
        {"Item": "Golbraikh-Tropsha form", "Value": "Absolute |R²-R0²|<0.1 (classic)"},
        {
            "Item": "Pairwise multiplicity family",
            "Value": "Bonferroni, Holm and BH use valid completed Wilcoxon tests; every planned pair, valid/excluded counts and undefined/skipped statuses are exported",
        },
        {
            "Item": "Final model-selection policy",
            "Value": "Calibration_Model_Selection ranks calibration-only nested Q²; holdout Model_Comparison is exploratory and selection-contaminated if used to choose a best model",
        },
        {
            "Item": "Stepwise p-value role",
            "Value": "Screening criteria only; forward entry uses p-enter/BIC/applicable CV, backward removal uses p_remove only, repeats to a stable retained state, and then refreshes BIC/CV; no confirmatory post-selection inference",
        },
        {
            "Item": "Small-cluster interval policy",
            "Value": "Whole-cluster intervals carry explicit very-coarse (<10 groups) or low-precision (10–19 groups) warnings and remain fixed-prediction exploratory intervals",
        },
        {
            "Item": "Statistical diagnostic display",
            "Value": "Model_Statistical_Checks and the equation tab share averaged baseline-skill failures, sourced domain-specific screening conventions, user response-unit error tolerances, representative GT components, actual tuning grids, raw-equation prediction parity and validation-independence diagnostics",
        },
    ]
    for model_name, res in detailed_results.items():
        rows.extend(
            [
                {"Item": f"Model: {model_name}", "Value": ""},
                {
                    "Item": "  chosen_alpha / C / length",
                    "Value": res.get("chosen_alpha"),
                },
                {
                    "Item": "  chosen_n_components / k",
                    "Value": res.get("chosen_n_components"),
                },
                {
                    "Item": "  actual_fitted_n_components",
                    "Value": res.get("actual_fitted_n_components"),
                },
                {
                    "Item": "  actual_fitted_n_components_by_outer_fold",
                    "Value": json.dumps(res.get("actual_fitted_n_components_by_outer_fold", [])),
                },
                {
                    "Item": "  chosen_tree (depth, leaf, n_est)",
                    "Value": str(res.get("chosen_tree")),
                },
                {
                    "Item": "  deployment tuning provenance",
                    "Value": json.dumps(res.get("deployment_tuning_provenance", {}), ensure_ascii=False),
                },
                {
                    "Item": "  final optimized model provenance",
                    "Value": json.dumps(res.get("optimized_model_provenance", {}), ensure_ascii=False),
                },
                {
                    "Item": "  outer-fit feature/hyperparameter stability",
                    "Value": json.dumps(
                        build_selection_stability_summary(res), ensure_ascii=False
                    ),
                },
                {"Item": "  repeats completed/requested", "Value": f"{res.get('n_repeats_completed', res.get('n_repeats'))}/{res.get('n_repeats_requested', res.get('n_repeats'))}"},
                {"Item": "  actual outer folds by repeat", "Value": str(res.get("actual_outer_folds_by_repeat", []))},
                {"Item": "  representative repeat zero-based", "Value": res.get("representative_repeat_index_zero_based")},
                {"Item": "  representative split SHA256", "Value": res.get("representative_split_sha256")},
                {"Item": "  n_features used", "Value": res.get("p_vars")},
                {"Item": "  adjusted R2 model df", "Value": res.get("adjusted_r2_model_df")},
                {"Item": "  adjusted R2 residual df", "Value": res.get("adjusted_r2_residual_df")},
                {"Item": "  adjusted R2 proxy type", "Value": res.get("adjusted_r2_proxy_type")},
                {"Item": "  adjusted R2 coefficient floor", "Value": res.get("adjusted_r2_coefficient_floor")},
                {
                    "Item": "  OLS effective design rank (N/A for non-OLS)",
                    "Value": res.get("effective_rank") if model_name == "OLS MLR" else None,
                },
                {
                    "Item": "  fitted predictor count",
                    "Value": res.get("fitted_predictor_count", res.get("p_vars")),
                },
                {
                    "Item": "  OLS inference status",
                    "Value": res.get("inference_status"),
                },
                {
                    "Item": f"Selector status: {model_name}",
                    "Value": f"{res.get('feature_selection_status')}; reduced={res.get('feature_selection_applied')}; {res.get('feature_selection_reason')}",
                },
                {
                    "Item": f"Selector settings: {model_name}",
                    "Value": str(res.get("feature_selection_settings")),
                },
                {
                    "Item": f"Selector diagnostics: {model_name}",
                    "Value": json.dumps(res.get("feature_selection_diagnostics", {}), ensure_ascii=False),
                },
                {
                    "Item": f"Training diagnostic status: {model_name}",
                    "Value": json.dumps(res.get("outlier_diagnostic_status", {}), ensure_ascii=False),
                },
                {
                    "Item": f"Training diagnostic summary: {model_name}",
                    "Value": res.get("outlier_diagnostic_summary", ""),
                },
                {
                    "Item": f"Training outlier flags: {model_name}",
                    "Value": res.get("n_outliers"),
                },
                {
                    "Item": f"Training outlier diagnostic error: {model_name}",
                    "Value": res.get("outlier_diagnostic_error", ""),
                },
                {
                    "Item": f"Importance basis: {model_name}",
                    "Value": res.get("importance_basis"),
                },
                {
                    "Item": f"Model warnings: {model_name}",
                    "Value": json.dumps(
                        res.get("model_warnings", []), ensure_ascii=False
                    ),
                },
            ]
        )
    return rows


def build_selection_stability_summary(res):
    """Summarize feature/hyperparameter variation across all recorded outer fits."""
    folds = [
        (repeat.get("repeat_index_zero_based"), fold)
        for repeat in res.get("repeat_provenance", [])
        for fold in repeat.get("q2", {}).get("outer_folds", [])
        if "selected_feature_names" in fold
    ]
    if not folds:
        return {
            "status": "unavailable_legacy_or_missing_outer_fold_selection_provenance",
            "n_outer_fits": 0,
        }
    feature_counts = {}
    feature_set_counts = {}
    alpha_counts, component_counts, tree_counts = {}, {}, {}
    selected_sizes = []
    for _, fold in folds:
        features = [str(value) for value in fold.get("selected_feature_names", [])]
        selected_sizes.append(len(features))
        for feature in features:
            feature_counts[feature] = feature_counts.get(feature, 0) + 1
        set_key = json.dumps(sorted(features), ensure_ascii=False)
        feature_set_counts[set_key] = feature_set_counts.get(set_key, 0) + 1
        for value, counts in (
            (fold.get("chosen_alpha"), alpha_counts),
            (fold.get("chosen_n_components"), component_counts),
            (fold.get("chosen_tree"), tree_counts),
        ):
            if value is not None:
                key = json.dumps(_json_safe(value), sort_keys=True, ensure_ascii=False)
                counts[key] = counts.get(key, 0) + 1
    n_folds = len(folds)
    return {
        "status": "complete",
        "scope": "All recorded nested-Q2 outer-training fits across repeats; not independent experimental replication.",
        "n_outer_fits": n_folds,
        "feature_selection_frequency": {
            feature: {
                "n_selected": count,
                "frequency": float(count / n_folds),
            }
            for feature, count in sorted(feature_counts.items())
        },
        "selected_feature_count": {
            "min": int(min(selected_sizes)),
            "mean": float(np.mean(selected_sizes)),
            "max": int(max(selected_sizes)),
        },
        "unique_feature_sets": len(feature_set_counts),
        "feature_set_counts": feature_set_counts,
        "chosen_alpha_counts": alpha_counts,
        "chosen_components_or_k_counts": component_counts,
        "chosen_tree_counts": tree_counts,
    }


def build_calibration_selection_rows(detailed_results):
    """Rank model families using calibration-only nested Q², never holdout metrics."""
    rows = []
    for name, res in detailed_results.items():
        stability = build_selection_stability_summary(res)
        feature_frequency = stability.get("feature_selection_frequency", {})
        rows.append(
            {
                "Model": name,
                "Q2_CV_Avg": res.get("q2_cv", float("nan")),
                "Q2_CV_Std": res.get("q2_cv_std", float("nan")),
                "N_Repeats": res.get("n_repeats", 1),
                "Actual_Outer_Folds_By_Repeat": json.dumps(
                    res.get("actual_outer_folds_by_repeat", [])
                ),
                "Outer_Fits_With_Stability_Provenance": stability.get("n_outer_fits", 0),
                "Unique_Outer_Feature_Sets": stability.get("unique_feature_sets"),
                "Selected_Feature_Count_Min_Mean_Max": json.dumps(
                    stability.get("selected_feature_count", {})
                ),
                "Outer_Feature_Selection_Frequency_JSON": json.dumps(
                    feature_frequency, ensure_ascii=False
                ),
                "Outer_Hyperparameter_Stability_JSON": json.dumps(
                    {
                        key: stability.get(key, {})
                        for key in (
                            "chosen_alpha_counts",
                            "chosen_components_or_k_counts",
                            "chosen_tree_counts",
                        )
                    },
                    ensure_ascii=False,
                ),
                "Selection_Stability_Status": stability.get("status"),
                "Selection_Basis": (
                    "Calibration-only pooled nested out-of-fold Q²; higher is better. "
                    "No external/holdout predictions or metrics enter this ranking."
                ),
                "External_Data_Role": (
                    "Freeze the selected specification before one final evaluation on "
                    "untouched external data; do not re-rank on that external set."
                ),
            }
        )
    rows.sort(
        key=lambda row: (
            not np.isfinite(row["Q2_CV_Avg"]),
            -row["Q2_CV_Avg"] if np.isfinite(row["Q2_CV_Avg"]) else 0.0,
            row["Model"],
        )
    )
    finite_rank = 0
    for row in rows:
        if np.isfinite(row["Q2_CV_Avg"]):
            finite_rank += 1
            row["Rank"] = finite_rank
        else:
            row["Rank"] = "Unranked"
    return [{"Rank": row.pop("Rank"), **row} for row in rows]


def build_final_evaluation_protocol_rows(detailed_results):
    """Executable freeze-then-final-evaluate checklist for manuscript-valid reporting."""
    selection = build_calibration_selection_rows(detailed_results)
    finite_selection = [row for row in selection if isinstance(row.get("Rank"), int)]
    selected = finite_selection[0]["Model"] if finite_selection else "No finite calibration selection"
    representative = detailed_results.get(selected, {})
    steps = [
        ("1 — Select using calibration only", selected, "Use the highest finite averaged nested-Q² model in Calibration_Model_Selection; do not consult Model_Comparison for this choice."),
        ("2 — Freeze the specification", representative.get("representative_selection_policy", "first completed repeat"), "Freeze model family, feature procedure, tuning policy, preprocessing and the prespecified representative. Save the model and provenance before new external evaluation."),
        ("3 — Collect untouched validation data", "New experiment/site/season preferred", "Use untouched observations only. Do not tune, refit, select features, choose repeats or choose models using these final observations. Preserve group/cluster independence and inspect exact duplicate rows."),
        ("4 — Generate fixed predictions", "Saved RAP_MODEL_7 / ClosedPipeline", "Use Predict New or tools/external_validation_analysis.py with the frozen pipeline. The external-analysis tool performs no fitting or selection."),
        ("5 — Report final quality", "R², RMSEP, CCC, RPD, residuals and intervals", "Negative or zero R² fails mean-baseline skill. Apply domain-specific error tolerances and report sourced screening conventions only with their limitations; GT cannot rescue failed averaged performance."),
        ("6 — Scope of the current workbook", "Exploratory all-model holdout analysis", "Because all selected models have holdout metrics in this workbook, its Model_Comparison sheet is not an untouched final evaluation after model selection."),
    ]
    return [
        {"Step": step, "Frozen_or_Required_Item": item, "Procedure": procedure}
        for step, item, procedure in steps
    ]


def build_comparison_rows(detailed_results):
    """Exploratory holdout ranking; not valid for uncontaminated final selection."""
    rows = [
        {
            "Model": name,
            "RMSEP_Avg": res.get("rmsep", float("nan")),
            "R2_Ext_Avg": res.get("r2_ext", float("nan")),
            "CCC_Ext_Avg": res.get("ccc_ext", float("nan")),
            "RPD_Avg": res.get("rpd_ext", float("nan")),
            "GT_Status_Representative": gt_status(res.get("gt", {})),
            "GT_Status_Exploratory_External_Best": gt_status(external_best_gt_record(res)),
            "N_Repeats": res.get("n_repeats", 1),
            "Ranking_Role": (
                "Exploratory holdout ranking only. Choosing the best model here makes "
                "its holdout performance selection-contaminated; use "
                "Calibration_Model_Selection for final model choice."
            ),
        }
        for name, res in detailed_results.items()
    ]
    rows.sort(
        key=lambda r: (
            not np.isfinite(r["RMSEP_Avg"]),
            r["RMSEP_Avg"] if np.isfinite(r["RMSEP_Avg"]) else 0.0,
            r["Model"],
        )
    )
    finite_rank = 0
    for row in rows:
        if np.isfinite(row["RMSEP_Avg"]):
            finite_rank += 1
            row["Rank"] = finite_rank
        else:
            row["Rank"] = "Unranked"
    # Put Rank first in each dict
    return [{"Rank": row.pop("Rank"), **row} for row in rows]


def get_glossary_lines():
    return [
        "STATISTICAL GLOSSARY & SCIENTIFIC VALIDITY GUIDE",
        "=" * 72,
        "VALIDATION",
        "Q² is pooled out-of-fold R² from nested cross-validation. Feature selection,",
        "Stepwise selection, tuning and scaling are repeated on each outer-training fold.",
        "With a group column, outer and inner folds keep groups disjoint.",
        "Feature selection, Stepwise, mean handling and scaling are refitted inside every inner-tuning training fold as well as every outer-training fold.",
        "Stepwise forward entry uses p-enter, BIC and the applicable 12 <= n < 50 quick-CV gate; all eligible candidates are ranked deterministically by p-value, BIC, CV and feature-content digest, independent of column order.",
        "Backward removal uses p_remove only and repeats to a stable retained state, then refreshes BIC/CV; selection p-values are not confirmatory inference.",
        "Final model-family selection uses calibration-only nested Q². Freeze that specification, then evaluate once on new untouched data.",
        "The workbook's all-model holdout comparison is exploratory; Final_Evaluation_Protocol gives the freeze-then-evaluate procedure.",
        "Separate external data must contain every calibration predictor; features are never silently intersected.",
        "",
        "METRICS",
        "R² = 1 − SS_res/SS_tot. RMSE = sqrt(mean((y−ŷ)²)).",
        "CCC = 2ρσ_yσ_ŷ/(σ_y²+σ_ŷ²+(μ_y−μ_ŷ)²), using population SDs.",
        "RPD = sample SD(y, ddof=1)/RMSE. Optional <2/2–3/≥3 bands are soil/NIR-style context-dependent heuristics, not universal laws.",
        "CCC, RPD and Golbraikh–Tropsha results are screening diagnostics, never independent-validation certificates.",
        "The equation tab and Model_Statistical_Checks show observed values, scopes, baseline failures, sourced screening conventions and computational integrity checks.",
        "Averaged Q²/R² ≤ 0 fails mean-baseline skill. Q² ≥ 0.5 and CCC ≥ 0.85 are labelled QSAR screening conventions; R²_Ext > 0.6 is one GT component. RMSE uses optional response-unit tolerances. None is a universal biological law.",
        "Tuning-grid checks and raw-equation prediction-parity tests establish computational integrity, not scientifically acceptable performance.",
        "CCC, RPD and GT are NaN/Undefined when their denominators or assumptions fail;",
        "zero is never substituted for an undefined statistic.",
        "",
        "ADJUSTED R² AND OLS INFERENCE",
        "Adjusted R² is descriptive for penalized, latent and selected models.",
        "Its model df, residual df, proxy type and coefficient floor are exported for every repeat.",
        "OLS effective design rank is OLS-only; other models report fitted predictor count separately.",
        "Residual s and Fisher F are reported only for prespecified, full-rank OLS with no feature selection requested.",
        "Rank-deficient, grouped-error or post-selection OLS returns Undefined s/F; adjusted R² uses the standardized fitted-design rank for OLS.",
        "",
        "REPEATS AND INTERVALS",
        "The representative repeat is the first completed repeat (normally seed 42), prespecified without inspecting any performance metric.",
        "Representative-repeat plots, equations, deployment and fixed-prediction intervals do not use external-best selection.",
        "Table metrics are repeat averages with completed/not-NaN/finite counts; external-best summaries are exploratory only.",
        "Repeat SD is a descriptive population SD and is Undefined with fewer than two finite repeats.",
        "",
        "IMPORTANCE AND DIAGNOSTICS",
        "Linear importance uses coefficients standardized in both X and y; raw-unit coefficients are separate.",
        "Tree importance is impurity-based. Univariate absolute correlation is explicitly a proxy.",
        "Validation squared Mahalanobis distances use the training reference and, for independent rows,",
        "a new-observation F control limit only when the unregularized covariance assumptions hold.",
        "Grouped data use descriptive robust upper tails without the classical independent-row F limit.",
        "Within-sample distances always use robust upper tails; these are diagnostics, not Hotelling inference.",
        "Grouped bootstrap resamples complete groups; grouped Wilcoxon compares group-mean absolute errors.",
        "Fewer than 10 groups gives a very-coarse interval warning; 10–19 remains low-precision and exploratory.",
        "Grouped p-values remain exploratory after model selection and require more than five test groups.",
        "Bonferroni, Holm and BH adjustments use valid completed tests; planned, valid, skipped and",
        "undefined pair counts and reasons are exported. Undefined p-values are never labelled nonsignificant.",
        "Residual × feature heatmaps are diagnostics, not additive prediction contributions.",
        "Model convergence and optimizer warnings are retained in reports and must be inspected.",
        "",
        "Y-SCRAMBLING",
        "Reported p-values use (n_ge+1)/(n_valid+1). They are Monte Carlo permutation p-values,",
        "not exhaustive exact p-values. Failed permutations are excluded and explicitly reported.",
        "Grouped runs default to within-group restricted permutations; whole-group and explicitly",
        "unrestricted alternatives are recorded with their exchangeability assumptions.",
    ]


def get_about_lines():
    return [
        "REGRESSION ANALYZER PRO",
        f"Version: {APP_VERSION}",
        "General-purpose regression for tabular predictors and a continuous response.",
        "Fourteen models, nested Q², optional group-disjoint validation, external validation,",
        "Y-scrambling, optional SHAP, diagnostics, Excel reports and portable saved models.",
        "New analyses use Raw X followed by training-fold StandardScaler; legacy Mean-Centering",
        "saved models remain supported. The two operations would otherwise be redundant.",
        "Developed by Dr. Abdelhalim Khaled — Plant Ecophysiology, University of Concepción.",
    ]


def _prepare_shap_data(
    res, seed=2026, explained_max_rows=200, background_max_rows=100
):
    """Select actual training rows for SHAP explanation/background with full provenance."""
    Xtr = np.asarray(res["Xtr"], dtype=float)
    if Xtr.ndim != 2 or len(Xtr) < 1:
        raise ValueError("SHAP requires a nonempty two-dimensional training matrix.")
    explained_idx = _seeded_subsample_indices(len(Xtr), explained_max_rows, seed)
    background_idx = _seeded_subsample_indices(
        len(Xtr), min(int(background_max_rows), len(Xtr)), int(seed) + 1
    )
    source_ids = np.asarray(
        res.get("train_sample_ids", np.arange(len(Xtr))), dtype=int
    ).ravel()
    if len(source_ids) != len(Xtr):
        raise ValueError("SHAP source-row IDs are not aligned with the training matrix.")
    metadata = {
        "sampling_seed": int(seed),
        "background_seed": int(seed) + 1,
        "explained_max_rows": int(explained_max_rows),
        "background_max_rows": int(background_max_rows),
        "explained_local_indices": explained_idx.tolist(),
        "background_local_indices": background_idx.tolist(),
        "explained_original_source_rows_zero_based": source_ids[explained_idx].tolist(),
        "background_original_source_rows_zero_based": source_ids[background_idx].tolist(),
        "background_design": "actual_training_rows_without_kmeans_or_synthetic_background",
    }
    return Xtr[explained_idx], Xtr[background_idx], metadata


def _shap_value_array(shap_values):
    """Extract a numeric SHAP matrix once for summary and source-row exports."""
    if shap_values is None:
        return None
    values = getattr(shap_values, "values", shap_values)
    array = np.asarray(values, dtype=float)
    if array.ndim == 3 and array.shape[0] == 1:
        array = array[0]
    return array


class DataSetupWizardDialog(tk.Toplevel):
    def __init__(self, parent):
        super().__init__(parent)
        self.title("🛠️ Step-by-Step Data & Validation Setup")
        self.geometry("650x720")
        self.transient(parent)
        self.grab_set()

        self.result = None
        self.cal_alignment_report = None
        self.ext_alignment_report = None
        self.cal_x_raw = None
        self.cal_y_raw = None
        self.ext_x_raw = None
        self.ext_y_raw = None

        main_frame = ttk.Frame(self, padding=15)
        main_frame.pack(fill=tk.BOTH, expand=True)

        ttk.Label(
            main_frame,
            text="Welcome to Regression Analyzer Pro! Configure datasets and validation.",
            font=("Arial", 11, "bold"),
        ).pack(anchor="w", pady=(0, 10))

        cal_frame = ttk.LabelFrame(
            main_frame, text="1. Calibration Dataset (Required)", padding=10
        )
        cal_frame.pack(fill=tk.X, pady=5)

        ttk.Button(
            cal_frame, text="📁 Browse Predictor Matrix (X)", command=self.load_cal_x
        ).pack(side=tk.LEFT, padx=5)
        self.lbl_cal_x = ttk.Label(
            cal_frame, text="No file selected", foreground="gray"
        )
        self.lbl_cal_x.pack(side=tk.LEFT, padx=5)

        ttk.Button(
            cal_frame, text="📁 Browse Target File (y)", command=self.load_cal_y
        ).pack(side=tk.LEFT, padx=(20, 5))
        self.lbl_cal_y = ttk.Label(
            cal_frame, text="No file selected", foreground="gray"
        )
        self.lbl_cal_y.pack(side=tk.LEFT, padx=5)

        val_frame = ttk.LabelFrame(
            main_frame, text="2. Validation & Split Method", padding=10
        )
        val_frame.pack(fill=tk.X, pady=10)

        self.val_mode_var = tk.StringVar(value="split")

        rb1 = ttk.Radiobutton(
            val_frame,
            text="Automatically split Calibration data into Train / Test",
            variable=self.val_mode_var,
            value="split",
            command=self.toggle_mode,
        )
        rb1.pack(anchor="w", pady=2)

        split_sub_frame = ttk.Frame(val_frame)
        split_sub_frame.pack(fill=tk.X, padx=20, pady=5)

        ttk.Label(split_sub_frame, text="Split Algorithm:").grid(
            row=0, column=0, sticky="w", padx=5, pady=2
        )
        self.split_algo_var = tk.StringVar(value="Kennard-Stone")
        split_cb = ttk.Combobox(
            split_sub_frame,
            textvariable=self.split_algo_var,
            values=["Kennard-Stone", "Random Split"],
            state="readonly",
            width=18,
        )
        split_cb.grid(row=0, column=1, sticky="w", padx=5, pady=2)

        ttk.Label(split_sub_frame, text="Test Set Percentage:").grid(
            row=0, column=2, sticky="w", padx=(15, 5), pady=2
        )
        self.test_pct_var = tk.StringVar(value="25%")
        pct_cb = ttk.Combobox(
            split_sub_frame,
            textvariable=self.test_pct_var,
            values=["15%", "20%", "25%", "30%", "35%"],
            state="readonly",
            width=8,
        )
        pct_cb.grid(row=0, column=3, sticky="w", padx=5, pady=2)

        ttk.Label(split_sub_frame, text="Random Split Repeats (N):").grid(
            row=1, column=0, sticky="w", padx=5, pady=(8, 2)
        )
        self.repeats_var = tk.StringVar(value="10")
        repeats_spin = ttk.Spinbox(
            split_sub_frame, from_=1, to=100, textvariable=self.repeats_var, width=8
        )
        repeats_spin.grid(row=1, column=1, sticky="w", padx=5, pady=(8, 2))

        rb2 = ttk.Radiobutton(
            val_frame,
            text="Use a separate external dataset file",
            variable=self.val_mode_var,
            value="separate",
            command=self.toggle_mode,
        )
        rb2.pack(anchor="w", pady=(10, 2))

        self.ext_file_frame = ttk.Frame(val_frame)
        self.ext_file_frame.pack(fill=tk.X, padx=20, pady=5)

        self.btn_ext_x = ttk.Button(
            self.ext_file_frame,
            text="📁 External Predictors (X_ext)",
            command=self.load_ext_x,
            state=tk.DISABLED,
        )
        self.btn_ext_x.pack(side=tk.LEFT, padx=5)
        self.lbl_ext_x = ttk.Label(
            self.ext_file_frame, text="Not loaded", foreground="gray"
        )
        self.lbl_ext_x.pack(side=tk.LEFT, padx=5)

        self.btn_ext_y = ttk.Button(
            self.ext_file_frame,
            text="📁 External Target (y_ext)",
            command=self.load_ext_y,
            state=tk.DISABLED,
        )
        self.btn_ext_y.pack(side=tk.LEFT, padx=(20, 5))
        self.lbl_ext_y = ttk.Label(
            self.ext_file_frame, text="Not loaded", foreground="gray"
        )
        self.lbl_ext_y.pack(side=tk.LEFT, padx=5)

        confirm_btn = ttk.Button(
            main_frame,
            text="🚀 Confirm & Proceed to Column Selection",
            command=self.on_next,
        )
        confirm_btn.pack(pady=10, ipadx=10, ipady=5)

    def toggle_mode(self):
        if self.val_mode_var.get() == "separate":
            self.btn_ext_x.config(state=tk.NORMAL)
            self.btn_ext_y.config(state=tk.NORMAL)
        else:
            self.btn_ext_x.config(state=tk.DISABLED)
            self.btn_ext_y.config(state=tk.DISABLED)

    def _read_table(self, path):
        lower = path.lower()
        if lower.endswith(".csv"):
            return pd.read_csv(path)
        if lower.endswith(".xlsx") or lower.endswith(".xls"):
            return pd.read_excel(path)
        raise ValueError("Unsupported file type. Use .csv or .xlsx.")

    def _load_table(self, attr, label_attr, title):
        """Shared loader for the four dataset files (calibration/external X/y)."""
        path = filedialog.askopenfilename(
            title=title, filetypes=[("CSV/Excel files", "*.csv *.xlsx")]
        )
        if path:
            try:
                setattr(self, attr, self._read_table(path))
                getattr(self, label_attr).config(
                    text=os.path.basename(path), foreground="green"
                )
            except Exception as e:
                messagebox.showerror("Error", str(e), parent=self)

    def load_cal_x(self):
        self._load_table(
            "cal_x_raw", "lbl_cal_x", "Select Calibration Predictor Matrix X"
        )

    def load_cal_y(self):
        self._load_table(
            "cal_y_raw", "lbl_cal_y", "Select Calibration Target Property y"
        )

    def load_ext_x(self):
        self._load_table(
            "ext_x_raw", "lbl_ext_x", "Select External Predictor Matrix X_ext"
        )

    def load_ext_y(self):
        self._load_table(
            "ext_y_raw", "lbl_ext_y", "Select External Target Property y_ext"
        )

    def on_next(self):
        if self.cal_x_raw is None or self.cal_y_raw is None:
            messagebox.showwarning(
                "Warning",
                "Please load Calibration Predictor Matrix (X) and Target (y) files first.",
                parent=self,
            )
            return

        if self.val_mode_var.get() == "separate" and (
            self.ext_x_raw is None or self.ext_y_raw is None
        ):
            messagebox.showwarning(
                "Warning",
                "Please load both External Predictors (X) and Target (y) files.",
                parent=self,
            )
            return

        cal_res = ColumnSelectorDialog(
            self,
            self.cal_x_raw,
            self.cal_y_raw,
            title="Select Columns for Calibration Data",
            allow_group=True,
        )
        self.wait_window(cal_res)

        if not cal_res.result:
            return
        df_X_cal, df_y_cal = cal_res.result
        self.cal_alignment_report = cal_res.report

        df_X_ext, df_y_ext = None, None
        ext_groups = None
        ext_group_column = None
        if self.val_mode_var.get() == "separate":
            ext_res = ColumnSelectorDialog(
                self,
                self.ext_x_raw,
                self.ext_y_raw,
                title="Select Columns for External Test Data",
                allow_group=True,
                data_role="external",
            )
            self.wait_window(ext_res)
            if not ext_res.result:
                return
            df_X_ext, df_y_ext = ext_res.result
            self.ext_alignment_report = ext_res.report
            ext_groups = ext_res.group_labels
            ext_group_column = ext_res.group_column

        # Both values below come from editable controls: parse defensively so a
        # cleared or mistyped field shows a friendly message instead of a raw crash.
        try:
            test_ratio = float(self.test_pct_var.get().replace("%", "")) / 100.0
        except ValueError:
            messagebox.showwarning(
                "Invalid value",
                "Test-set percentage must be a number (e.g. 25%).",
                parent=self,
            )
            return
        try:
            n_repeats = (
                int(self.repeats_var.get())
                if self.split_algo_var.get() == "Random Split"
                else 1
            )
            if n_repeats < 1:
                raise ValueError
        except ValueError:
            messagebox.showwarning(
                "Invalid value",
                "Random-split repeats must be a whole number >= 1.",
                parent=self,
            )
            return

        if (
            cal_res.group_column is not None
            and self.val_mode_var.get() == "split"
            and self.split_algo_var.get() != "Random Split"
        ):
            messagebox.showwarning(
                "Grouped validation",
                "Use Random Split when a group/block column is selected; grouped Kennard-Stone is not implemented.",
                parent=self,
            )
            return
        self.result = {
            "df_X_cal": df_X_cal,
            "df_y_cal": df_y_cal,
            "cal_groups": cal_res.group_labels,
            "group_column": cal_res.group_column,
            "val_mode": self.val_mode_var.get(),
            "split_algo": self.split_algo_var.get(),
            "test_size": test_ratio,
            "random_split_repeats": n_repeats,
            "df_X_ext": df_X_ext,
            "df_y_ext": df_y_ext,
            "ext_groups": ext_groups,
            "ext_group_column": ext_group_column,
            "cal_alignment_report": self.cal_alignment_report,
            "ext_alignment_report": self.ext_alignment_report,
        }
        self.destroy()


def align_xy_by_sample_id(df_x, df_y, x_id_column, y_id_column):
    """Match unique nonmissing IDs exactly and reorder y to X without intersection."""
    if x_id_column not in df_x.columns or y_id_column not in df_y.columns:
        raise ValueError("Selected sample-ID columns must exist in their respective files.")
    x = df_x.reset_index(drop=True).copy()
    y = df_y.reset_index(drop=True).copy()
    def normalized(frame, column, label):
        raw = frame[column]
        if raw.isna().any():
            raise ValueError(f"{label} sample IDs contain missing values.")
        values = raw.map(lambda value: str(value).strip())
        if (values == "").any():
            raise ValueError(f"{label} sample IDs contain blank values.")
        duplicated = values[values.duplicated()].unique().tolist()
        if duplicated:
            raise ValueError(f"{label} sample IDs must be unique; duplicates include {duplicated[:8]}.")
        return values
    x_ids = normalized(x, x_id_column, "X")
    y_ids = normalized(y, y_id_column, "y")
    x_set, y_set = set(x_ids), set(y_ids)
    if x_set != y_set:
        missing_y = sorted(x_set - y_set)
        extra_y = sorted(y_set - x_set)
        raise ValueError(
            f"Sample-ID sets differ; missing from y={missing_y[:8]}, absent from X={extra_y[:8]}. "
            "Nothing was intersected or truncated."
        )
    y_positions = {value: idx for idx, value in enumerate(y_ids)}
    order = [y_positions[value] for value in x_ids]
    aligned_y = y.iloc[order].reset_index(drop=True)
    report = {
        "method": "unique_sample_id_match_y_reordered_to_X",
        "x_id_column": str(x_id_column),
        "y_id_column": str(y_id_column),
        "matched_id_count": int(len(x)),
        "retained_sample_ids_before_complete_case": x_ids.tolist(),
        "y_original_row_order_zero_based_after_match": [int(v) for v in order],
    }
    return x, aligned_y, report


def normalize_group_labels(group_raw):
    """Trim nonmissing group labels and reject blanks with physical source positions."""
    normalized = group_raw.map(
        lambda value: value if pd.isna(value) else str(value).strip()
    )
    blank_mask = group_raw.notna() & normalized.eq("")
    if blank_mask.any():
        positions = np.flatnonzero(blank_mask.to_numpy()).tolist()
        raise ValueError(
            "Group labels cannot be blank or whitespace-only; zero-based data-row "
            f"positions: {positions[:20]}. Genuinely missing values are unchanged."
        )
    return normalized


class ColumnSelectorDialog(tk.Toplevel):
    def __init__(
        self,
        parent,
        df_x_raw,
        df_y_raw,
        title="Select Columns and Variables",
        allow_group=False,
        data_role="calibration",
    ):
        super().__init__(parent)
        self.title(title)
        self.geometry("590x620")
        self.transient(parent)
        self.grab_set()

        self.df_x_raw = df_x_raw
        self.df_y_raw = df_y_raw
        self.result = None
        self.group_labels = None
        self.group_column = None
        self.allow_group = allow_group
        self.data_role = str(data_role)

        main_frame = ttk.Frame(self, padding=10)
        main_frame.pack(fill=tk.BOTH, expand=True)

        y_frame = ttk.LabelFrame(main_frame, text="Dependent Variable (y)", padding=8)
        y_frame.pack(fill=tk.X, pady=5)

        ttk.Label(y_frame, text="Target Column:").pack(side=tk.LEFT, padx=5)
        self.y_col_var = tk.StringVar()
        y_cb = ttk.Combobox(
            y_frame,
            textvariable=self.y_col_var,
            values=list(df_y_raw.columns),
            state="readonly",
        )
        if len(df_y_raw.columns) > 0:
            y_cb.current(0)
        y_cb.pack(side=tk.LEFT, fill=tk.X, expand=True, padx=5)

        id_frame = ttk.LabelFrame(
            main_frame, text="Optional Sample-ID Alignment (recommended for separate X/y files)", padding=8
        )
        id_frame.pack(fill=tk.X, pady=(0, 5))
        self.x_id_col_var = tk.StringVar(value="(None)")
        self.y_id_col_var = tk.StringVar(value="(None)")
        ttk.Label(id_frame, text="X ID:").grid(row=0, column=0, sticky="w", padx=4)
        ttk.Combobox(
            id_frame, textvariable=self.x_id_col_var,
            values=["(None)"] + [str(c) for c in df_x_raw.columns],
            state="readonly", width=20,
        ).grid(row=0, column=1, sticky="ew", padx=4)
        ttk.Label(id_frame, text="y ID:").grid(row=0, column=2, sticky="w", padx=4)
        ttk.Combobox(
            id_frame, textvariable=self.y_id_col_var,
            values=["(None)"] + [str(c) for c in df_y_raw.columns],
            state="readonly", width=20,
        ).grid(row=0, column=3, sticky="ew", padx=4)
        ttk.Label(
            id_frame,
            text="Choose both for exact unique matching; y is reordered to X. Choose neither for confirmed positional pairing.",
            wraplength=520,
        ).grid(row=1, column=0, columnspan=4, sticky="w", padx=4, pady=(4, 0))

        if allow_group:
            group_frame = ttk.LabelFrame(
                main_frame, text="Experimental Group / Block (optional)", padding=8
            )
            group_frame.pack(fill=tk.X, pady=(0, 5))
            ttk.Label(group_frame, text="Group column:").pack(side=tk.LEFT)
            self.group_col_var = tk.StringVar(value="(None)")
            group_cb = ttk.Combobox(
                group_frame,
                textvariable=self.group_col_var,
                values=["(None)"] + [str(c) for c in df_x_raw.columns],
                state="readonly",
                width=24,
            )
            group_cb.pack(side=tk.LEFT, fill=tk.X, expand=True, padx=5)
            ttk.Label(
                group_frame,
                text="Excluded from X; used for grouped splitting and inference",
            ).pack(side=tk.LEFT)

        x_frame = ttk.LabelFrame(main_frame, text="Predictor Features (X)", padding=8)
        x_frame.pack(fill=tk.BOTH, expand=True, pady=5)

        btn_box = ttk.Frame(x_frame)
        btn_box.pack(fill=tk.X, pady=2)
        ttk.Button(
            btn_box,
            text="Select All",
            command=lambda: self.x_listbox.select_set(0, tk.END),
        ).pack(side=tk.LEFT, padx=2)
        ttk.Button(
            btn_box,
            text="Deselect All",
            command=lambda: self.x_listbox.selection_clear(0, tk.END),
        ).pack(side=tk.LEFT, padx=2)

        self.x_listbox = tk.Listbox(x_frame, selectmode=tk.MULTIPLE, exportselection=0)
        x_scroll = ttk.Scrollbar(
            x_frame, orient=tk.VERTICAL, command=self.x_listbox.yview
        )
        self.x_listbox.configure(yscrollcommand=x_scroll.set)

        self.x_listbox.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        x_scroll.pack(side=tk.RIGHT, fill=tk.Y)

        for col in df_x_raw.columns:
            self.x_listbox.insert(tk.END, str(col))
        self.x_listbox.select_set(0, tk.END)

        ttk.Button(main_frame, text="Confirm Columns", command=self.on_confirm).pack(
            pady=10
        )

    def _validate_basic_selection(self, sel_indices, target_col):
        if not sel_indices:
            messagebox.showwarning("Warning", "Please select at least one predictor column.", parent=self)
            return False
        if not target_col:
            messagebox.showwarning("Warning", "Please select a target property column.", parent=self)
            return False
        if len(self.df_x_raw.columns) != len(set(map(str, self.df_x_raw.columns))):
            messagebox.showerror("Duplicate columns", "Predictor column names must be unique.", parent=self)
            return False
        if len(self.df_y_raw.columns) != len(set(map(str, self.df_y_raw.columns))):
            messagebox.showerror("Duplicate columns", "Target column names must be unique.", parent=self)
            return False
        return True

    def _align_xy_inputs(self, target_col):
        x_id_column, y_id_column = self.x_id_col_var.get(), self.y_id_col_var.get()
        x_selected, y_selected = x_id_column != "(None)", y_id_column != "(None)"
        if x_selected != y_selected:
            messagebox.showwarning("Sample-ID alignment", "Select both X and y ID columns, or neither.", parent=self)
            return None
        if y_selected and target_col == y_id_column:
            messagebox.showwarning("Sample-ID alignment", "The y ID column cannot also be the target.", parent=self)
            return None
        if x_selected:
            try:
                self.df_x_raw, self.df_y_raw, report = align_xy_by_sample_id(
                    self.df_x_raw, self.df_y_raw, x_id_column, y_id_column
                )
            except ValueError as exc:
                messagebox.showerror("Sample-ID alignment", str(exc), parent=self)
                return None
            return x_id_column, True, report
        if len(self.df_x_raw) != len(self.df_y_raw):
            messagebox.showerror(
                "Row count mismatch",
                f"X has {len(self.df_x_raw)} rows but y has {len(self.df_y_raw)} rows. Nothing was truncated. Use sample-ID alignment or reload equal row counts.",
                parent=self,
            )
            return None
        confirmed = messagebox.askokcancel(
            "Confirm sample alignment",
            "X and y will be paired strictly by row position. Confirm that every X/y row pair is the SAME sample.",
            parent=self,
        )
        return (x_id_column, False, {}) if confirmed else None

    def _warn_dropped_rows(self, n_dropped, n_loaded, dropped_positions):
        if n_dropped <= 0:
            return
        high_missing = n_dropped / max(1, n_loaded) > 0.10
        messagebox.showwarning(
            "Rows removed",
            f"{n_dropped} row(s) with missing/non-numeric/nonfinite X or y (or missing group) were removed ({100*n_dropped/max(1,n_loaded):.1f}% of input). {n_loaded-n_dropped} complete samples remain.\n"
            + ("WARNING: more than 10% of rows were removed; check missingness bias and sample size.\n" if high_missing else "")
            + f"Original zero-based row positions (first 20): {dropped_positions[:20]}",
            parent=self,
        )

    def _set_validated_group_labels(self, group_raw, paired, group_idx):
        """Normalize, reject blanks and enforce the role-specific group count."""
        try:
            group_raw = normalize_group_labels(group_raw)
        except ValueError as exc:
            messagebox.showerror("Blank group labels", str(exc), parent=self)
            return False
        self.group_labels = group_raw.loc[paired].reset_index(drop=True)
        self.group_column = str(self.df_x_raw.columns[group_idx])
        minimum_groups = 2 if self.data_role == "external" else 3
        if self.group_labels.nunique() < minimum_groups:
            messagebox.showwarning(
                "Groups",
                f"At least {minimum_groups} non-missing groups/blocks are required for this {self.data_role} design.",
                parent=self,
            )
            return False
        return True

    def on_confirm(self):
        sel_indices = self.x_listbox.curselection()
        target_col = self.y_col_var.get()
        if not self._validate_basic_selection(sel_indices, target_col):
            return
        aligned = self._align_xy_inputs(target_col)
        if aligned is None:
            return
        x_id_column, x_id_selected, id_alignment_report = aligned
        group_idx = None
        if self.allow_group and self.group_col_var.get() != "(None)":
            group_idx = [str(c) for c in self.df_x_raw.columns].index(
                self.group_col_var.get()
            )
        x_id_idx = (
            [str(c) for c in self.df_x_raw.columns].index(x_id_column)
            if x_id_selected else None
        )
        sel_cols = [
            self.df_x_raw.columns[i] for i in sel_indices
            if i != group_idx and i != x_id_idx
        ]
        if not sel_cols:
            messagebox.showwarning(
                "Warning",
                "The group column cannot be the only selected predictor.",
                parent=self,
            )
            return
        df_x = self.df_x_raw[sel_cols].copy()
        df_y = self.df_y_raw[[target_col]].copy()
        group_raw = (
            self.df_x_raw.iloc[:, group_idx].copy() if group_idx is not None else None
        )
        n_loaded = len(df_x)

        def _to_numeric_clean(df):
            out = df.copy()
            for c in out.columns:
                if out[c].dtype == object:
                    out[c] = out[c].astype(str).str.replace(",", ".", regex=False)
            out = out.apply(pd.to_numeric, errors="coerce")
            return out.replace([np.inf, -np.inf], np.nan)

        df_x = _to_numeric_clean(df_x)
        df_y = _to_numeric_clean(df_y)
        paired = (
            df_x.notna().all(axis=1).to_numpy() & df_y.notna().all(axis=1).to_numpy()
        )
        if group_raw is not None:
            paired &= group_raw.notna().to_numpy()
        dropped_positions = np.flatnonzero(~paired).tolist()
        retained_positions = np.flatnonzero(paired).tolist()
        df_x = df_x.loc[paired].reset_index(drop=True)
        df_y = df_y.loc[paired].reset_index(drop=True)
        if group_raw is not None and not self._set_validated_group_labels(
            group_raw, paired, group_idx
        ):
            return
        n_dropped = n_loaded - len(df_x)
        self._warn_dropped_rows(n_dropped, n_loaded, dropped_positions)
        if len(df_x) < 3:
            messagebox.showwarning(
                "Warning",
                "Fewer than 3 complete samples remain after cleaning.",
                parent=self,
            )
            return
        retained_sample_ids = (
            self.df_x_raw.loc[paired, x_id_column].map(lambda value: str(value).strip()).tolist()
            if x_id_selected else None
        )
        self.report = {
            "alignment": id_alignment_report.get("method", "positional, explicitly confirmed by user"),
            **id_alignment_report,
            "retained_sample_ids": retained_sample_ids,
            "input_rows": n_loaded,
            "retained_rows": len(df_x),
            "removed_rows": n_dropped,
            "removed_row_positions_zero_based": dropped_positions,
            "retained_row_positions_zero_based": retained_positions,
            "removed_fraction": n_dropped / max(1, n_loaded),
            "high_missingness_warning": (n_dropped / max(1, n_loaded) > 0.10),
            "group_column": self.group_column,
        }
        self.result = (df_x, df_y)
        self.destroy()


# ==============================================================================
# INTERACTIVE PLOT VIEWER WINDOW
# ==============================================================================


class PlotViewerWindow(tk.Toplevel):
    def __init__(self, parent, detailed_results):
        super().__init__(parent)
        self.title("📈 Predicted vs. Original Correlation Plotter & Customizer")
        self.geometry("880x640")
        self.minsize(680, 500)
        self.resizable(True, True)
        self.transient(parent)

        self.detailed_results = detailed_results
        model_names = list(detailed_results.keys())

        if not model_names:
            messagebox.showwarning(
                "Warning",
                "Please run models first before opening plotter!",
                parent=self,
            )
            self.destroy()
            return

        control_frame = ttk.LabelFrame(
            self, text="🎨 Plot Customization & Options", padding=10
        )
        control_frame.pack(fill=tk.X, padx=10, pady=10)

        ttk.Label(control_frame, text="Model:").grid(
            row=0, column=0, sticky="w", padx=5, pady=2
        )
        self.model_var = tk.StringVar(value=model_names[0])
        self.model_cb = ttk.Combobox(
            control_frame,
            textvariable=self.model_var,
            values=model_names,
            state="readonly",
            width=22,
        )
        self.model_cb.grid(row=0, column=1, sticky="w", padx=5, pady=2)
        self.model_cb.bind("<<ComboboxSelected>>", lambda e: self.update_plot())

        ttk.Label(control_frame, text="Dataset:").grid(
            row=0, column=2, sticky="w", padx=(15, 5), pady=2
        )
        self.dataset_var = tk.StringVar(value="Validation (Test)")
        dataset_cb = ttk.Combobox(
            control_frame,
            textvariable=self.dataset_var,
            values=[
                "Calibration (Train)",
                "Validation (Test)",
                "Combined (Separate Train & Test Series)",
                "All Points Pooled (Train + Test Combined)",
            ],
            state="readonly",
            width=38,
        )
        dataset_cb.grid(row=0, column=3, sticky="w", padx=5, pady=2)
        dataset_cb.bind("<<ComboboxSelected>>", lambda e: self.update_plot())

        ttk.Label(control_frame, text="Title:").grid(
            row=1, column=0, sticky="w", padx=5, pady=2
        )
        self.title_entry = ttk.Entry(control_frame, width=25)
        self.title_entry.insert(0, "Predicted vs Original Values")
        self.title_entry.grid(row=1, column=1, sticky="w", padx=5, pady=2)

        ttk.Label(control_frame, text="X Label:").grid(
            row=1, column=2, sticky="w", padx=(15, 5), pady=2
        )
        self.xlabel_entry = ttk.Entry(control_frame, width=20)
        self.xlabel_entry.insert(0, "Original (Actual) Values")
        self.xlabel_entry.grid(row=1, column=3, sticky="w", padx=5, pady=2)

        ttk.Label(control_frame, text="Y Label:").grid(
            row=1, column=4, sticky="w", padx=(15, 5), pady=2
        )
        self.ylabel_entry = ttk.Entry(control_frame, width=20)
        self.ylabel_entry.insert(0, "Predicted Values")
        self.ylabel_entry.grid(row=1, column=5, sticky="w", padx=5, pady=2)

        ttk.Label(control_frame, text="Fig BgColor:").grid(
            row=2, column=0, sticky="w", padx=5, pady=2
        )
        self.fig_bg_var = tk.StringVar(value="white")
        fig_bg_cb = ttk.Combobox(
            control_frame,
            textvariable=self.fig_bg_var,
            values=["white", "lightgray", "ivory", "linen", "whitesmoke"],
            state="readonly",
            width=12,
        )
        fig_bg_cb.grid(row=2, column=1, sticky="w", padx=5, pady=2)

        ttk.Label(control_frame, text="Axes BgColor:").grid(
            row=2, column=2, sticky="w", padx=(15, 5), pady=2
        )
        self.ax_bg_var = tk.StringVar(value="white")
        ax_bg_cb = ttk.Combobox(
            control_frame,
            textvariable=self.ax_bg_var,
            values=["white", "whitesmoke", "lightyellow", "aliceblue", "seashell"],
            state="readonly",
            width=12,
        )
        ax_bg_cb.grid(row=2, column=3, sticky="w", padx=5, pady=2)

        ttk.Button(
            control_frame, text="🔄 Apply Changes", command=self.update_plot
        ).grid(row=2, column=5, padx=5, pady=2, sticky="e")

        self.fig = Figure(figsize=(8, 4.0), dpi=100)
        self.ax = self.fig.add_subplot(111)

        self.canvas = FigureCanvasTkAgg(self.fig, master=self)
        self.canvas.draw()
        self.canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True, padx=10, pady=5)
        self.canvas.get_tk_widget().config(width=760, height=320)

        self.stats_legend_frame = ttk.LabelFrame(
            self, text="📊 Model Statistics & Legend", padding=10
        )
        self.stats_legend_frame.pack(fill=tk.X, padx=10, pady=5)

        self.stats_sub_frame = ttk.Frame(self.stats_legend_frame)
        self.stats_sub_frame.pack(side=tk.LEFT, fill=tk.BOTH, expand=True, padx=5)

        self.legend_sub_frame = ttk.Frame(self.stats_legend_frame)
        self.legend_sub_frame.pack(side=tk.RIGHT, fill=tk.BOTH, expand=True, padx=5)

        ttk.Label(
            self.stats_sub_frame, text="Model Statistics:", font=("Arial", 9, "bold")
        ).pack(anchor="w", pady=(0, 2))
        self.stats_text = scrolledtext.ScrolledText(
            self.stats_sub_frame, wrap=tk.WORD, font=("Consolas", 9), height=5, width=45
        )
        self.stats_text.pack(fill=tk.BOTH, expand=True)
        self.stats_text.config(state=tk.DISABLED)

        ttk.Label(
            self.legend_sub_frame, text="Plot Legend:", font=("Arial", 9, "bold")
        ).pack(anchor="w", pady=(0, 2))
        self.legend_text = scrolledtext.ScrolledText(
            self.legend_sub_frame,
            wrap=tk.WORD,
            font=("Consolas", 9),
            height=5,
            width=45,
        )
        self.legend_text.pack(fill=tk.BOTH, expand=True)
        self.legend_text.config(state=tk.DISABLED)

        bottom_frame = ttk.Frame(self, padding=5)
        bottom_frame.pack(fill=tk.X, padx=10, pady=5)

        toolbar = NavigationToolbar2Tk(self.canvas, bottom_frame)
        toolbar.update()
        toolbar.pack(side=tk.LEFT)

        ttk.Button(
            bottom_frame, text="💾 Save High-Res Figure", command=self.save_figure
        ).pack(side=tk.RIGHT, padx=5)

        self.update_plot()

    def set_stats_legend(self, stats_content, legend_content):
        self.stats_text.config(state=tk.NORMAL)
        self.stats_text.delete(1.0, tk.END)
        self.stats_text.insert(tk.END, stats_content)
        self.stats_text.config(state=tk.DISABLED)

        self.legend_text.config(state=tk.NORMAL)
        self.legend_text.delete(1.0, tk.END)
        self.legend_text.insert(tk.END, legend_content)
        self.legend_text.config(state=tk.DISABLED)

    def _plot_single_set(
        self,
        m_name,
        res,
        key_true,
        key_pred,
        color,
        set_label,
        custom_title,
        circle_desc,
    ):
        """Scatter + 1:1 line + fit for ONE dataset; returns (stats_text, legend_text).

        Shared by the Validation and Calibration branches of update_plot so the
        two stay identical by construction. Statistics are always recomputed
        from the exact points shown, so the numbers match the figure.
        """
        y_true = res[key_true]
        y_pred = res[key_pred]
        r2_val = (
            float(r2_score(y_true, y_pred))
            if len(y_true) > 1 and np.std(y_true) > 0
            else float("nan")
        )
        rmse_val = (
            float(math.sqrt(mean_squared_error(y_true, y_pred)))
            if len(y_true) > 0
            else float("nan")
        )
        ccc_val = concordance_correlation_coefficient(y_true, y_pred)
        rpd_val = calculate_rpd(y_true, rmse_val)
        repeats_note = ""
        if res.get("n_repeats", 1) > 1:
            repeats_note = representative_plot_note(res, points_and_stats=True)

        self.ax.scatter(
            y_true,
            y_pred,
            color=color,
            edgecolors="k",
            alpha=0.8,
            s=50,
            label=set_label,
        )
        all_vals = np.concatenate([y_true, y_pred])
        min_v, max_v = np.min(all_vals), np.max(all_vals)
        margin = (max_v - min_v) * 0.08 if max_v != min_v else 1.0
        lims = [min_v - margin, max_v + margin]
        self.ax.plot(lims, lims, "k--", lw=1.5, label="Ideal 1:1 Line")

        m, b = 0.0, 0.0
        fit_available = len(y_true) > 1 and np.std(y_true) > 0
        if fit_available:
            m, b = np.polyfit(y_true, y_pred, 1)
            x_line = np.array(lims)
            y_line = m * x_line + b
            self.ax.plot(
                x_line, y_line, color=color, lw=1.5, label=f"Fit: y = {m:.2f}x {b:+.2f}"
            )

        self.ax.set_title(
            custom_title or f"{m_name} - {set_label}", fontsize=12, fontweight="bold"
        )
        self.ax.set_xlim(lims)
        self.ax.set_ylim(lims)

        line_desc = "Blue" if color == "#1f77b4" else "Orange"
        stats_text = (
            f"【 Model Statistics ({set_label}) 】\n"
            f"• R² = {r2_val:.4f}  |  RMSE = {rmse_val:.4f}\n"
            f"• CCC = {ccc_val:.4f}  |  RPD = {rpd_val:.3f}  |  n = {len(y_true)}"
            f"{repeats_note}"
        )
        fit_description = (
            f"• {line_desc} Solid Line: Regression Fit (y = {m:.2f}x {b:+.2f})"
            if fit_available
            else f"• {line_desc} Regression Fit: unavailable (constant target or n < 2)"
        )
        legend_text = (
            f"【 Plot Legend 】\n"
            f"• {circle_desc}\n"
            f"• Black Dashed Line: Ideal 1:1 Line\n"
            f"{fit_description}"
        )
        return stats_text, legend_text

    def _plot_series(self, series, fit_mode="none"):
        """Shared drawing block for the multi-series views (Pooled / Combined):
        scatters every series, draws the 1:1 line on shared limits, and adds
        either one pooled fit across all points or a separate fit per series.
        series: list of (y_true, y_pred, color, label).
        Returns (lims, fits) with fits = [(m, b, color, label), ...].
        """
        all_vals = np.concatenate([np.concatenate([yt, yp]) for yt, yp, _, _ in series])
        min_v, max_v = np.min(all_vals), np.max(all_vals)
        margin = (max_v - min_v) * 0.08 if max_v != min_v else 1.0
        lims = [min_v - margin, max_v + margin]
        for yt, yp, color, label in series:
            self.ax.scatter(
                yt, yp, color=color, edgecolors="k", alpha=0.8, s=50, label=label
            )
        self.ax.plot(lims, lims, "k--", lw=1.5, label="Ideal 1:1 Line")
        fits = []
        x_line = np.array(lims)
        if fit_mode == "pooled":
            yt_all = np.concatenate([s[0] for s in series])
            yp_all = np.concatenate([s[1] for s in series])
            if len(yt_all) > 1 and np.std(yt_all) > 0:
                m, b = np.polyfit(yt_all, yp_all, 1)
                self.ax.plot(
                    x_line,
                    m * x_line + b,
                    color="purple",
                    lw=1.5,
                    label=f"Pooled Fit: y = {m:.2f}x {b:+.2f}",
                )
                fits.append((m, b, "purple", "Pooled"))
        elif fit_mode == "separate":
            for yt, yp, color, label in series:
                if len(yt) > 1 and np.std(yt) > 0:
                    m, b = np.polyfit(yt, yp, 1)
                    short = label.split(" (")[0]
                    self.ax.plot(
                        x_line,
                        m * x_line + b,
                        color=color,
                        lw=1.5,
                        linestyle="-",
                        label=f"{short} Fit: y={m:.2f}x{b:+.2f}",
                    )
                    fits.append((m, b, color, label))
        return lims, fits

    def _update_pooled_plot(self, m_name, res, custom_title):
        y_train = res["y_train"]
        y_hat_train = res["y_hat_train"]
        y_test = res["y_test"]
        y_hat_ext = res["y_hat_ext"]

        y_true_pooled = np.concatenate([y_train, y_test])
        y_pred_pooled = np.concatenate([y_hat_train, y_hat_ext])

        r2_val = (
            float(r2_score(y_true_pooled, y_pred_pooled))
            if len(y_true_pooled) > 1 and np.std(y_true_pooled) > 0
            else float("nan")
        )
        rmse_val = (
            float(math.sqrt(mean_squared_error(y_true_pooled, y_pred_pooled)))
            if len(y_true_pooled) > 0
            else float("nan")
        )
        ccc_val = concordance_correlation_coefficient(y_true_pooled, y_pred_pooled)
        rpd_val = calculate_rpd(y_true_pooled, rmse_val)

        lims, fits = self._plot_series(
            [
                (y_train, y_hat_train, "#ff7f0e", "Calibration"),
                (y_test, y_hat_ext, "#1f77b4", "Validation"),
            ],
            fit_mode="pooled",
        )
        self.ax.set_title(
            custom_title or f"{m_name} - Pooled (n = {len(y_true_pooled)})",
            fontsize=12,
            fontweight="bold",
        )
        self.ax.set_xlim(lims)
        self.ax.set_ylim(lims)
        repeats_note = ""
        if res.get("n_repeats", 1) > 1:
            repeats_note = representative_plot_note(res, points_and_stats=False)
        stats_text = (
            f"【 Pooled Statistics (Train + Test Combined) 】\n"
            f"• Pooled R² = {r2_val:.4f}  |  Pooled RMSE = {rmse_val:.4f}\n"
            f"• Pooled CCC = {ccc_val:.4f}  |  Pooled RPD = {rpd_val:.3f}  |  Total n = {len(y_true_pooled)}"
            f"{repeats_note}"
        )
        pooled_fit_description = (
            f"• Purple Solid Line: Pooled Fit (y = {fits[0][0]:.2f}x {fits[0][1]:+.2f})"
            if fits
            else "• Purple Pooled Fit: unavailable (constant pooled target or n < 2)"
        )
        legend_text = (
            f"【 Plot Legend 】\n"
            f"• Orange Circles: Calibration Points\n"
            f"• Blue Circles: Validation Points\n"
            f"{pooled_fit_description}"
        )
        self.set_stats_legend(stats_text, legend_text)


    def _update_combined_plot(self, m_name, res, custom_title):
        y_train = res["y_train"]
        y_hat_train = res["y_hat_train"]
        y_test = res["y_test"]
        y_hat_ext = res["y_hat_ext"]

        lims, fits = self._plot_series(
            [
                (y_train, y_hat_train, "#ff7f0e", "Calibration (Train)"),
                (y_test, y_hat_ext, "#1f77b4", "Validation (Test)"),
            ],
            fit_mode="separate",
        )

        self.ax.set_title(
            custom_title or f"{m_name} - Combined Calibration & Validation",
            fontsize=12,
            fontweight="bold",
        )
        self.ax.set_xlim(lims)
        self.ax.set_ylim(lims)

        # Recompute from the actual points shown
        r2_cal = (
            float(r2_score(y_train, y_hat_train))
            if len(y_train) > 1 and np.std(y_train) > 0
            else float("nan")
        )
        rmse_cal = (
            float(math.sqrt(mean_squared_error(y_train, y_hat_train)))
            if len(y_train) > 0
            else float("nan")
        )
        r2_val = (
            float(r2_score(y_test, y_hat_ext))
            if len(y_test) > 1 and np.std(y_test) > 0
            else float("nan")
        )
        rmse_val = (
            float(math.sqrt(mean_squared_error(y_test, y_hat_ext)))
            if len(y_test) > 0
            else float("nan")
        )
        rpd_val = calculate_rpd(y_test, rmse_val)
        repeats_note = ""
        if res.get("n_repeats", 1) > 1:
            repeats_note = representative_plot_note(res, points_and_stats=True)

        stats_text = (
            f"【 Combined Series Statistics 】\n"
            f"• Calibration: R² = {r2_cal:.4f} | RMSE = {rmse_cal:.4f} (n = {len(y_train)})\n"
            f"• Validation:  R² = {r2_val:.4f}  | RMSE = {rmse_val:.4f} | RPD = {rpd_val:.3f} (n = {len(y_test)})"
            f"{repeats_note}"
        )
        separate_fit_note = (
            "• Solid Lines: Separate fits for eligible nonconstant series"
            if fits
            else "• Separate regression fits: unavailable (constant targets or n < 2)"
        )
        legend_text = (
            "【 Plot Legend 】\n"
            "• Orange Circles: Calibration (Train)\n"
            "• Blue Circles: Validation (Test)\n"
            + separate_fit_note
        )
        self.set_stats_legend(stats_text, legend_text)


    def update_plot(self):
        m_name = self.model_var.get()
        d_type = self.dataset_var.get()
        res = self.detailed_results.get(m_name)
        if not res:
            return

        fig_bg = self.fig_bg_var.get()
        ax_bg = self.ax_bg_var.get()
        self.ax.clear()
        self.fig.patch.set_facecolor(fig_bg)
        self.ax.set_facecolor(ax_bg)

        custom_title = self.title_entry.get()
        custom_xlabel = self.xlabel_entry.get() or "Original (Actual) Values"
        custom_ylabel = self.ylabel_entry.get() or "Predicted Values"

        if "Validation" in d_type:
            stats_text, legend_text = self._plot_single_set(
                m_name,
                res,
                "y_test",
                "y_hat_ext",
                "#1f77b4",
                "Validation (Test)",
                custom_title,
                "Blue Circles: Validation Samples",
            )
            self.set_stats_legend(stats_text, legend_text)

        elif "Calibration" in d_type:
            stats_text, legend_text = self._plot_single_set(
                m_name,
                res,
                "y_train",
                "y_hat_train",
                "#ff7f0e",
                "Calibration (Train)",
                custom_title,
                "Orange Circles: Calibration Samples",
            )
            self.set_stats_legend(stats_text, legend_text)

        elif "Pooled" in d_type:
            self._update_pooled_plot(m_name, res, custom_title)
        else:
            self._update_combined_plot(m_name, res, custom_title)

        self.ax.set_xlabel(custom_xlabel, fontsize=10)
        self.ax.set_ylabel(custom_ylabel, fontsize=10)
        self.ax.grid(True, linestyle=":", alpha=0.6)
        self.fig.tight_layout()
        self.canvas.draw()

    def save_figure(self):
        file_path = filedialog.asksaveasfilename(
            defaultextension=".png",
            filetypes=[
                ("PNG Image", "*.png"),
                ("PDF Document", "*.pdf"),
                ("SVG Vector", "*.svg"),
                ("JPEG Image", "*.jpg"),
            ],
            title="Save Correlation Plot",
        )
        if file_path:
            try:
                self.fig.savefig(file_path, dpi=300, bbox_inches="tight")
                messagebox.showinfo(
                    "Success",
                    f"Figure saved successfully to:\n{file_path}",
                    parent=self,
                )
            except Exception as e:
                messagebox.showerror("Error", str(e), parent=self)


# ==============================================================================
# MAIN DESKTOP GUI APPLICATION
# ==============================================================================


def guard_models_busy(func):
    """Prevent model-dependent operations while any model/scramble job is active."""

    @functools.wraps(func)
    def wrapped(self, *args, **kwargs):
        if self._models_busy_guard():
            return None
        return func(self, *args, **kwargs)

    return wrapped


def _prepare_calibration_groups(setup_data, labels, n_samples, val_mode):
    if labels is None:
        return None
    if len(labels) != n_samples:
        raise ValueError("Calibration group labels are not aligned with X/y.")
    groups = _group_codes(labels, n_samples)
    if len(np.unique(groups)) < 3:
        raise ValueError("At least three groups/blocks are required for grouped calibration validation.")
    if val_mode == "split" and setup_data.get("split_algo") != "Random Split":
        raise ValueError("Grouped validation requires Random Split and group-aware Q².")
    return groups


def _prepare_external_arrays(setup_data, X_cal_proc_df, ext_group_labels):
    df_X_ext = setup_data["df_X_ext"].reset_index(drop=True)
    df_y_ext = setup_data["df_y_ext"].reset_index(drop=True)
    ext_groups = None
    if ext_group_labels is not None:
        if len(ext_group_labels) != len(df_X_ext):
            raise ValueError("External group labels are not aligned with external X/y.")
        ext_groups = _group_codes(ext_group_labels, len(ext_group_labels))
        if len(np.unique(ext_groups)) < 2:
            raise ValueError("External whole-cluster bootstrap requires at least two groups.")
    missing = [c for c in X_cal_proc_df.columns if c not in df_X_ext.columns]
    if missing:
        raise ValueError(f"External test is missing calibration features: {missing[:8]}")
    common = list(X_cal_proc_df.columns)
    X_test = df_X_ext[common].apply(pd.to_numeric, errors="coerce").values
    y_test = df_y_ext.iloc[:, 0].values.astype(float)
    report = setup_data.get("ext_alignment_report") or {}
    test_ids = np.asarray(report.get("retained_row_positions_zero_based", np.arange(len(df_X_ext))), dtype=int)
    if not np.all(np.isfinite(X_test)) or not np.all(np.isfinite(y_test)):
        raise ValueError("External test contains non-numeric, missing, or infinite cells after alignment.")
    return ext_groups, common, X_test, y_test, test_ids


def _prepare_run_data(setup_data, ui):
    is_fast = bool(ui["is_fast"])
    prep_method = ui["prep_method"]
    feat_method_ui = ui["feat_method"]
    extended_tree_grid_ui = _extended_tree_grid(ui)
    df_X_cal = setup_data["df_X_cal"]
    df_y_cal = setup_data["df_y_cal"]
    val_mode = setup_data["val_mode"]
    if len(df_X_cal) != len(df_y_cal):
        raise ValueError(
            f"Sample count mismatch between X ({len(df_X_cal)}) and y ({len(df_y_cal)})."
        )
    if len(df_X_cal) < 3:
        raise ValueError("At least 3 complete calibration samples are required.")

    X_cal_df = df_X_cal.reset_index(drop=True)
    y_cal_df = df_y_cal.reset_index(drop=True)
    X_cal_proc_df = apply_preprocessing(X_cal_df, method="Raw")
    X_cal_all = X_cal_proc_df.values
    y_cal_all = y_cal_df.iloc[:, 0].values.astype(float)
    if not np.all(np.isfinite(X_cal_all)) or not np.all(np.isfinite(y_cal_all)):
        raise ValueError("Calibration data contain missing or infinite values.")
    cal_report = setup_data.get("cal_alignment_report") or {}
    cal_sample_ids = np.asarray(
        cal_report.get(
            "retained_row_positions_zero_based", np.arange(len(X_cal_df))
        ),
        dtype=int,
    )
    raw_groups = setup_data.get("cal_groups")
    cal_group_labels = (
        None if raw_groups is None else np.asarray(raw_groups, dtype=object).ravel()
    )
    cal_groups = _prepare_calibration_groups(
        setup_data, cal_group_labels, len(y_cal_all), val_mode
    )
    n_repeats = (
        setup_data.get("random_split_repeats", 1)
        if val_mode == "split"
        and setup_data.get("split_algo") == "Random Split"
        else 1
    )

    raw_ext_groups = setup_data.get("ext_groups")
    ext_group_labels = (
        None
        if raw_ext_groups is None
        else np.asarray(raw_ext_groups, dtype=object).ravel()
    )
    ext_groups = None
    common_features = X_test_fixed = y_test_fixed = test_sample_ids_fixed = None
    if val_mode != "split":
        (ext_groups, common_features, X_test_fixed, y_test_fixed,
         test_sample_ids_fixed) = _prepare_external_arrays(
            setup_data, X_cal_proc_df, ext_group_labels
        )
        n_repeats = 1

    return (is_fast, prep_method, feat_method_ui, extended_tree_grid_ui, val_mode, X_cal_proc_df, X_cal_all, y_cal_all, cal_report, cal_sample_ids, cal_group_labels, cal_groups, n_repeats, ext_group_labels, ext_groups, common_features, X_test_fixed, y_test_fixed, test_sample_ids_fixed)


def _run_data_digest(setup_data, val_mode, X_cal_proc_df, X_cal_all, y_cal_all, cal_group_labels, common_features, X_test_fixed, y_test_fixed, ext_group_labels):
    hasher = hashlib.sha256()
    def add_array(label, array):
        arr = np.ascontiguousarray(array)
        hasher.update((label + ":" + str(arr.shape) + ":" + str(arr.dtype) + "\n").encode("utf-8"))
        hasher.update(arr.tobytes())
    hasher.update(json.dumps([str(c) for c in X_cal_proc_df.columns], ensure_ascii=False).encode("utf-8"))
    add_array("calibration_X", X_cal_all)
    add_array("calibration_y", y_cal_all)
    if cal_group_labels is not None:
        hasher.update(str(setup_data.get("group_column")).encode("utf-8"))
        add_array("calibration_group_labels", cal_group_labels.astype(str))
    if val_mode != "split":
        hasher.update(json.dumps([str(c) for c in common_features], ensure_ascii=False).encode("utf-8"))
        add_array("external_X", X_test_fixed)
        add_array("external_y", y_test_fixed)
        if ext_group_labels is not None:
            hasher.update(str(setup_data.get("ext_group_column")).encode("utf-8"))
            add_array("external_group_labels", ext_group_labels.astype(str))
    return hasher.hexdigest()


def _tuning_grid_registry(is_fast, extended_tree_grid_ui):
    return {
        "PLSR_PCR_components": list(range(1, (2 if is_fast else 5) + 1)),
        "Ridge_alpha": [0.1, 1.0, 10.0] if is_fast else [1e-4, 1e-3, 0.01, 0.1, 0.5, 1.0, 5.0, 10.0, 50.0, 100.0],
        "Lasso_ElasticNet_alpha": [0.001, 0.01, 0.1] if is_fast else [1e-4, 1e-3, 0.01, 0.1, 0.5, 1.0, 5.0, 10.0, 50.0, 100.0],
        "SVR_C": [0.1, 1.0, 10.0] if is_fast else [0.1, 1.0, 10.0, 100.0],
        "GPR_initial_RBF_length": [0.5, 1.0, 2.0] if is_fast else [0.1, 0.5, 1.0, 2.0, 5.0],
        "MLP_alpha": [1e-3, 0.01, 0.1] if is_fast else [1e-4, 1e-3, 0.01, 0.1],
        "kNN_k_rule": _knn_grid_description(is_fast),
        "tree_grid_policy": {
            "light": {"non_GB_depths_rule": "[4,6] if n>=40 else [3,4]", "GB_depths": [2, 3], "leaves": [2, 3], "n_estimators": [50]},
            "extended_tree_grid": {"non_GB_depths_rule": "[3,4,6,8,10] if n>=60 else [3,4,6]", "GB_depths": [2, 3, 4, 5], "leaves": [1, 2, 3, 5], "n_estimators": [50, 100]},
            "leaf_filter_rule": "leaf < max(2, n//3)",
            "active_mode": "extended_tree_grid" if (extended_tree_grid_ui and not is_fast) else "light",
            "evaluation_design": (
                "single training-only holdout (Fast heuristic)" if is_fast
                else "two-repeat pooled-OOF inner CV; preprocessing/selection refitted per fold"
            ),
        },
    }


def _build_run_metadata(setup_data, ui, selected_models, is_fast, prep_method, feat_method_ui, extended_tree_grid_ui, val_mode, n_repeats, X_cal_proc_df, X_cal_all, y_cal_all, cal_report, cal_group_labels, cal_groups, ext_group_labels, ext_groups, common_features, X_test_fixed, y_test_fixed):
    data_digest = _run_data_digest(
        setup_data, val_mode, X_cal_proc_df, X_cal_all, y_cal_all,
        cal_group_labels, common_features, X_test_fixed, y_test_fixed,
        ext_group_labels,
    )
    tuning_grids = _tuning_grid_registry(is_fast, extended_tree_grid_ui)
    split_provenance_registry = {}
    q2_outer_design_registry = {}
    run_metadata = {
        "run_id": datetime.now().strftime("%Y%m%d_%H%M%S")
        + "_"
        + uuid.uuid4().hex[:8],
        "application_version": APP_VERSION,
        "result_contract_version": RESULT_CONTRACT_VERSION,
        "summary_export_schema": SUMMARY_EXPORT_SCHEMA,
        "model_payload_format": MODEL_FORMAT,
        "validation_mode": val_mode,
        "split_algorithm": (
            (
                "GroupShuffleSplit"
                if cal_groups is not None and val_mode == "split"
                else setup_data.get("split_algo", "External")
            )
            if val_mode == "split"
            else "External fixed set"
        ),
        "test_size": (
            setup_data.get("test_size") if val_mode == "split" else None
        ),
        "random_split_repeats": n_repeats,
        "requested_repeats": int(n_repeats),
        "speed_mode": "Fast" if is_fast else "Full",
        "preprocessing": prep_method,
        "feature_selection_requested": feat_method_ui,
        "extended_tree_grid": (extended_tree_grid_ui and not is_fast),
        "rmsec_tolerance_response_units": ui.get("rmsec_tolerance"),
        "rmsep_tolerance_response_units": ui.get("rmsep_tolerance"),
        "quality_screening_policy": {
            "headline": "averaged Q2 and external R2 baseline skill; representative GT cannot override",
            "negative_or_zero_q2_r2": "Fail",
            "q2_0_5": "QSAR screening convention only",
            "external_r2_0_6": "Golbraikh-Tropsha component only",
            "ccc_0_85": "optional QSAR benchmark; not stand-alone or universal",
            "rpd_bands": "context-dependent soil/NIR-style heuristics",
            "rmse": "user response-unit tolerance when supplied; otherwise descriptive",
            "references": dict(QUALITY_REFERENCE_DOIS),
        },
        "data_sha256": data_digest,
        "data_sha256_prefix": data_digest[:16],
        "numpy_version": np.__version__,
        "pandas_version": pd.__version__,
        "sklearn_version": sklearn.__version__,
        "selected_models": list(selected_models),
        "model_execution_policy": "Model-level failures are isolated; successful models continue and every outcome is exported without fabricated metrics.",
        "model_execution_status": [],
        "failed_models": {},
        "base_feature_names": [str(c) for c in X_cal_proc_df.columns],
        "base_seed": 42,
        "repeat_seed_rule": "42 + rep",
        "q2_outer_seed_rule": "seed + 1000",
        "inner_seed_rule": "outer_q2_seed + fold_no * 37",
        "outer_cv_folds": 3 if is_fast else 5,
        "inner_tuning_cv_folds": 2 if is_fast else 3,
        "requested_outer_cv_folds": 3 if is_fast else 5,
        "requested_inner_tuning_cv_folds": 2 if is_fast else 3,
        "fold_accounting_policy": "Requested folds are capped by available samples/groups; actual counts and fold memberships are stored per model and repeat.",
        "tuning_grids": tuning_grids,
        "data_hash_includes": "feature names, shape, dtype and bytes of calibration X/y and original group labels, plus external names/X/y/group labels when applicable",
        "calibration_alignment_report": cal_report,
        "external_alignment_report": setup_data.get("ext_alignment_report")
        or {},
        "calibration_group_levels": _group_level_map(cal_group_labels, cal_groups),
        "external_group_levels": _group_level_map(ext_group_labels, ext_groups),
        "target_scaling_policy": "Ridge/Lasso/ElasticNet/SVR/MLP/GPR training-only y mean/SD scaling inside estimator; SVR epsilon=0.05 scaled-y SD; original-y predictions",
        "scramble_seed_policy": {
            "Q2_seed": 777,
            "null_permutation_seeds": "10000 + permutation_index",
            "available_designs": [
                "auto",
                "within_groups",
                "whole_groups",
                "unrestricted",
            ],
            "grouped_default": "within_groups",
        },
        "outer_feature_selection_nested_in_Q2": True,
        "outer_hyperparameter_tuning_nested_in_Q2": True,
        "group_aware_validation": cal_groups is not None,
        "group_column": setup_data.get("group_column"),
        "n_groups": None if cal_groups is None else int(len(np.unique(cal_groups))),
        "external_group_aware_inference": ext_groups is not None,
        "external_group_column": setup_data.get("ext_group_column"),
        "n_external_groups": (
            None if ext_groups is None else int(len(np.unique(ext_groups)))
        ),
        "inner_validation_policy": "Feature selection, optional Stepwise selection, mean handling and StandardScaler are refitted on every inner-tuning training fold before its validation fold is transformed; outer validation remains untouched. Group labels are respected by inner CV and interval/Stepwise selection.",
        "provenance_storage_policy": "Full repeat split memberships and Q² outer local memberships are deduplicated by SHA-256; model-repeat records retain references and model-specific inner tuning. JSON run metadata is content-addressed and stored once per unique metadata document; normalized Q² memberships are design-level without model duplication.",
        "split_provenance_by_hash": split_provenance_registry,
        "q2_outer_design_by_hash": q2_outer_design_registry,
    }
    return (run_metadata, split_provenance_registry, q2_outer_design_registry)


def _preflight_repeat_splits(setup_data, val_mode, n_repeats, X_cal_all, y_cal_all, cal_groups, is_fast):
    split_cache = {}
    # Preflight every requested split before starting any model worker.
    for rep in range(n_repeats):
        seed = 42 + rep
        if val_mode == "split":
            split_key = (
                setup_data["split_algo"],
                setup_data["test_size"],
                seed,
            )
            if setup_data["split_algo"] == "Kennard-Stone":
                split_cache[split_key] = kennard_stone_split(
                    X_cal_all, test_size=setup_data["test_size"]
                )
            else:
                split_cache[split_key] = _holdout_split(
                    X_cal_all,
                    y_cal_all,
                    test_size=setup_data["test_size"],
                    seed=seed,
                    groups=cal_groups,
                )
            train_idx, _ = split_cache[split_key]
            if len(train_idx) < 4:
                raise ValueError(
                    f"Repeat {rep + 1}: at least four training samples are required for Q²."
                )
            if cal_groups is not None:
                _validate_group_cv_design(
                    X_cal_all[train_idx],
                    y_cal_all[train_idx],
                    cal_groups[train_idx],
                    3 if is_fast else 5,
                    seed + 1000,
                    f"Repeat {rep + 1} grouped validation",
                )
        else:
            if len(y_cal_all) < 4:
                raise ValueError(
                    "At least four calibration samples are required for Q²."
                )
            if cal_groups is not None:
                _validate_group_cv_design(
                    X_cal_all,
                    y_cal_all,
                    cal_groups,
                    3 if is_fast else 5,
                    seed + 1000,
                    "External-mode calibration Q²",
                )
    return split_cache


def _assemble_model_reporting(name, entry, representative, repeat_provenance, n_repeats, prep_method, feat_method_ui, q2_method, run_metadata):
    r2_adj_str = (
        f"{entry['r2_adj']:.4f}" if np.isfinite(entry["r2_adj"]) else "N/A"
    )
    quality = summarize_predictive_quality(entry)
    short_quality = (
        "Fail" if quality["symbol"] == "✗"
        else "Check" if quality["symbol"] == "△"
        else "Pass screens" if quality["symbol"] == "✓"
        else "Undefined"
    )
    status = f"{quality['symbol']} {short_quality}"
    result_row = (
            name,
            f"{entry['r2_train']:.4f}",
            r2_adj_str,
            f"{entry['rmsec']:.4f}",
            f"{entry['q2_cv']:.4f}",
            f"{entry['r2_ext']:.4f}",
            f"{entry['ccc_ext']:.4f}",
            f"{entry['rmsep']:.4f}",
            f"{entry['rpd_ext']:.3f}",
            status,
        )

    full_eq, _, _ = format_equation_or_summary(name, representative, _LINEAR_MODELS)
    sel = representative["selection"]
    s_disp = f"{representative['std_err']:.6g}" if np.isfinite(representative["std_err"]) else "N/A"
    f_disp = (
        f"{representative['f_stat']:.6g}"
        if np.isfinite(representative["f_stat"])
        else ("∞" if representative["f_stat"] == float("inf") else "N/A")
    )
    if representative["inference_status"] == "classical_prespecified_full_rank_OLS":
        inference_note = (
            "Prespecified full-rank OLS inference uses effective rank r and "
            "n − r − 1 residual degrees of freedom."
        )
    elif name == "OLS MLR":
        inference_note = (
            f"Classical OLS s/F are Undefined ({representative['inference_status']}); "
            "adjusted R² is descriptive only."
        )
    else:
        inference_note = "Adjusted R² is descriptive for linear models (N/A for nonlinear); residual s and Fisher F are prespecified full-rank OLS-only."
    diagnostic_text = format_statistical_checks(
        build_statistical_check_rows(name, entry)
    )
    n_ext = len(representative["y_test"])
    small_note = (
        f"\nCAUTION: external/test n={n_ext} < 20; validation statistics and GT are low precision."
        if 0 < n_ext < 20
        else ""
    )
    warning_note = (
        "\nMODEL WARNINGS: "
        + json.dumps(entry.get("model_warnings", []), ensure_ascii=False)
        if entry.get("model_warnings")
        else ""
    )
    rank_disp = (
        str(representative["effective_rank"])
        if name == "OLS MLR" and representative.get("effective_rank") is not None
        else "N/A (OLS-only quantity)"
    )
    equation_report = (
        f"{'='*88}\nMODEL: {name} | Preprocessing: {prep_method} | Run: {run_metadata['run_id']}\n"
        f"Q² policy: {q2_method}\n"
        f"Feature selection requested: {feat_method_ui} | Applied: {sel['applied']} | {sel['reason']}\n"
        f"Selector settings: {sel['settings']} | diagnostics: {sel.get('diagnostics', {})}\n"
        f"Representative repeat (prespecified first completed; seed {representative.get('repeat_seed')}) zero-based: {representative.get('repeat_index_zero_based')} | split SHA256: {representative.get('split_sha256')}\n"
        f"Training diagnostics: {representative.get('outlier_diagnostic_summary', 'not recorded')}\n"
        f"Observations n (representative repeat): {representative['n_obs']} | Fitted predictor count: {representative.get('fitted_predictor_count', representative['p_vars'])} | OLS effective design rank: {rank_disp} | OLS s: {s_disp} | OLS F: {f_disp}\n"
        f"OLS inference status: {representative['inference_status']}\n"
        f"{inference_note}\n"
        f"AVERAGED over {len(repeat_provenance)}/{n_repeats} completed/requested repeat(s): R²_Train={entry['r2_train']:.4f} | Q²_CV={entry['q2_cv']:.4f} | "
        f"R²_Ext={entry['r2_ext']:.4f} | RMSEP={entry['rmsep']:.4f} | CCC={entry['ccc_ext']:.4f} | RPD={entry['rpd_ext']:.3f}\n"
        f"REPRESENTATIVE repeat (prespecified without metric inspection; equation/predictions/GT): R²_Train={representative['r2_train']:.4f} | "
        f"Q²_CV={representative['q2_cv']:.4f} | R²_Ext={representative['r2_ext']:.4f} | RMSEP={representative['rmsep']:.4f} | "
        f"CCC={representative['ccc_ext']:.4f} | RPD={representative['rpd_ext']:.3f}\n"
        f"Golbraikh–Tropsha overall (representative repeat; secondary to averaged quality): {gt_status(representative["gt"])}\n"
        f"{diagnostic_text}\n"
        f"EQUATION IN ORIGINAL RAW FEATURE UNITS (representative repeat):\n{full_eq}\n{small_note}{warning_note}\n{'='*88}\n"
    )

    return result_row, equation_report


def _assemble_model_result(repeat_candidates, acc, n_repeats, repeat_provenance, run_metadata, name, prep_method, feat_method_ui, is_fast, extended_tree_grid_ui, ui, q2_description, all_model_warnings):
    representative, external_best = select_repeat_candidates(repeat_candidates)
    external_best_available = external_best is not None
    metric_summaries = {
        k: _repeat_metric_summary(v, n_repeats) for k, v in acc.items()
    }
    entry = {k: summary["mean"] for k, summary in metric_summaries.items()}
    for k, summary in metric_summaries.items():
        entry[k + "_std"] = summary["std"]
        for count_name in ("n_completed", "n_not_nan", "n_finite"):
            entry[f"{k}_{count_name}"] = summary[count_name]
    for k in _REPEAT_METRICS:
        entry["best_" + k] = external_best[k] if external_best_available else float("nan")
    actual_outer_folds = [
        item["q2"].get("actual_outer_folds") for item in repeat_provenance
    ]
    q2_method = q2_description(actual_outer_folds)
    run_metadata.setdefault("actual_outer_folds_by_model", {})[name] = (
        actual_outer_folds
    )
    run_metadata.setdefault("repeat_provenance_available_by_model", {})[name] = True
    entry.update(
        {
            "preprocessing": prep_method,
            "feature_selection": feat_method_ui,
            "n_repeats": n_repeats,
            "n_repeats_requested": int(n_repeats),
            "n_repeats_completed": int(len(repeat_provenance)),
            "repeat_provenance": repeat_provenance,
            "actual_outer_folds_by_repeat": actual_outer_folds,
            "representative_repeat_index_zero_based": representative.get(
                "repeat_index_zero_based"
            ),
            "representative_repeat_seed": representative.get("repeat_seed"),
            "representative_split_sha256": representative.get("split_sha256"),
            "representative_selection_policy": "first_completed_repeat_prespecified_without_metric_inspection",
            "external_best_repeat_index_zero_based": (
                external_best.get("repeat_index_zero_based") if external_best_available else None
            ),
            "external_best_repeat_seed": (
                external_best.get("repeat_seed") if external_best_available else None
            ),
            "external_best_split_sha256": (
                external_best.get("split_sha256") if external_best_available else None
            ),
            "external_best_selection_status": (
                "selected_maximum_finite_external_r2"
                if external_best_available
                else "undefined_no_finite_external_r2"
            ),
            "external_best_selection_role": (
                "exploratory_descriptive_only_not_used_for_equation_deployment_GT_or_intervals"
                if external_best_available
                else "undefined_no_finite_external_r2_no_external_best_repeat_exists"
            ),
            "external_best_gt": (
                external_best.get("gt")
                if external_best_available
                else _undefined_gt("No repeat has a finite external R² for external-best selection.")
            ),
            "q2_method": q2_method,
            "speed_mode": "Fast" if is_fast else "Full",
            "extended_tree_grid": bool(extended_tree_grid_ui and not is_fast),
            "feature_selection_applied": representative["selection"]["applied"],
            "feature_selection_status": representative["selection"].get("status"),
            "feature_selection_reason": representative["selection"]["reason"],
            "feature_selection_settings": representative["selection"]["settings"],
            "feature_selection_diagnostics": representative["selection"].get(
                "diagnostics", {}
            ),
            "n_obs": representative["n_obs"],
            "p_vars": representative["p_vars"],
            "adjusted_r2_model_df": representative.get("adjusted_r2_model_df"),
            "adjusted_r2_residual_df": representative.get("adjusted_r2_residual_df"),
            "adjusted_r2_proxy_type": representative.get("adjusted_r2_proxy_type"),
            "adjusted_r2_coefficient_floor": representative.get(
                "adjusted_r2_coefficient_floor"
            ),
            "effective_rank": representative["effective_rank"],
            "fitted_predictor_count": representative.get(
                "fitted_predictor_count", representative["p_vars"]
            ),
            "inference_status": representative["inference_status"],
            "std_err": representative["std_err"],
            "f_stat": representative["f_stat"],
            "gt": representative["gt"],
            "representative_metrics": {k: representative[k] for k in _REPEAT_METRICS},
            "representative_r2_ext": representative["r2_ext"],
            "intercept": representative["intercept"],
            "feature_names": representative["feature_names"],
            "coefficients": representative["coefficients"],
            "importance_values": representative["importance_values"],
            "train_sample_ids": representative["train_sample_ids"],
            "test_sample_ids": representative["test_sample_ids"],
            "y_train": representative["y_train"],
            "y_hat_train": representative["y_hat_train"],
            "y_test": representative["y_test"],
            "y_hat_ext": representative["y_hat_ext"],
            "trained_model": representative["trained_model"],
            "Xtr": representative["Xtr"],
            "Xte": representative["Xte"],
            "scaler": representative["scaler"],
            "vip_scores": representative["vip_scores"],
            "chosen_alpha": representative["chosen_alpha"],
            "chosen_n_components": representative["chosen_n_components"],
            "actual_fitted_n_components": representative.get("actual_fitted_n_components"),
            "optimized_model_provenance": representative.get("optimized_model_provenance", {}),
            "actual_fitted_n_components_by_outer_fold": [
                fold.get("actual_fitted_n_components")
                for item in repeat_provenance for fold in item.get("q2", {}).get("outer_folds", [])
            ],
            "chosen_tree": representative["chosen_tree"],
            "deployment_tuning_provenance": representative.get(
                "deployment_tuning_provenance", {}
            ),
            "mean_centering_mean": representative["mean_centering_mean"],
            "n_outliers": representative.get("n_outliers"),
            "outlier_diagnostic_status": representative.get(
                "outlier_diagnostic_status", {}
            ),
            "outlier_diagnostic_summary": representative.get(
                "outlier_diagnostic_summary", ""
            ),
            "outlier_diagnostic_error": representative.get(
                "outlier_diagnostic_error", ""
            ),
            "model_warnings": all_model_warnings,
            "independence_diagnostics": representative.get("independence_diagnostics", {}),
            "train_groups": representative.get("train_groups"),
            "train_group_labels": representative.get("train_group_labels"),
            "test_groups": representative.get("test_groups"),
            "test_group_labels": representative.get("test_group_labels"),
            "importance_basis": representative.get("importance_basis"),
            "stepwise_fallback_used": False,
            "stepwise_intercept_only": representative.get("stepwise_intercept_only", False),
            "stepwise_no_supported_predictor_reason": representative.get("stepwise_no_supported_predictor_reason", ""),
            "calibration_domain": representative.get("calibration_domain"),
            "X_train_base": representative["X_train_base"],
            "X_test_base": representative["X_test_base"],
            "base_feature_names": representative["base_feature_names"],
            "ui_snapshot": dict(ui),
            "run_metadata": run_metadata,
        }
    )

    return entry, representative, external_best, q2_method


def _evaluate_repeat_candidate(name, X_train_base, X_test_base, y_train, y_test, y_hat_train, y_hat_ext, fitted, q2_cv, rep, seed, split_sha256, q2_provenance, train_ids, test_ids, train_groups, train_group_labels, test_groups, test_group_labels, base_names, model_warnings, all_model_warnings):
    r2_ext = (
        float(r2_score(y_test, y_hat_ext))
        if len(y_test) > 1 and np.std(y_test) > 0
        else float("nan")
    )
    rmsep = float(math.sqrt(mean_squared_error(y_test, y_hat_ext)))
    train_sd = float(np.std(y_train, ddof=1)) if len(y_train) > 1 else float("nan")
    test_sd = float(np.std(y_test, ddof=1)) if len(y_test) > 1 else float("nan")
    r2_train = fitted["r2_train"]
    rmsec = fitted["rmsec"]
    nrmsec_sd = float(rmsec / train_sd) if np.isfinite(train_sd) and train_sd > 0 else float("nan")
    nrmsep_sd = float(rmsep / test_sd) if np.isfinite(test_sd) and test_sd > 0 else float("nan")
    ccc_ext = concordance_correlation_coefficient(y_test, y_hat_ext)
    rpd_ext = calculate_rpd(y_test, rmsep)
    gt = golbraikh_tropsha_criteria(y_test, y_hat_ext)
    vals = dict(
        r2_train=r2_train,
        r2_adj=fitted["r2_adj"],
        rmsec=rmsec,
        nrmsec_sd=nrmsec_sd,
        q2_cv=q2_cv,
        r2_ext=r2_ext,
        ccc_ext=ccc_ext,
        rmsep=rmsep,
        nrmsep_sd=nrmsep_sd,
        rpd_ext=rpd_ext,
    )
    try:
        (
            out_mask,
            outlier_diagnostic_summary,
            _,
            _,
            _,
            outlier_diagnostic_status,
        ) = detect_outliers_residual_leverage(
            y_train,
            y_hat_train,
            fitted["Xtr"],
            return_status=True,
            groups=train_groups,
        )
        n_outliers = (
            int(outlier_diagnostic_status["n_combined_flags"])
            if outlier_diagnostic_status.get("status") == "complete"
            else float("nan")
        )
        outlier_diagnostic_error = outlier_diagnostic_status.get("error", "")
    except (
        ValueError,
        TypeError,
        IndexError,
        ZeroDivisionError,
        np.linalg.LinAlgError,
        FloatingPointError,
    ) as outlier_error:
        n_outliers = float("nan")
        outlier_diagnostic_error = str(outlier_error)
        outlier_diagnostic_summary = (
            "Diagnostics unavailable because the diagnostic procedure failed: "
            + str(outlier_error)
        )
        outlier_diagnostic_status = {
            "status": "diagnostic_procedure_failed",
            "error": str(outlier_error),
            "n_combined_flags": None,
        }

    independence_diagnostics = assess_validation_independence(
        X_train_base, X_test_base, y_train, y_test,
        train_group_labels=train_group_labels,
        test_group_labels=test_group_labels,
    )
    for message in independence_diagnostics["warnings"]:
        all_model_warnings.append({
            "repeat_index_zero_based": int(rep),
            "category": "validation_independence",
            "message": message,
        })
    candidate = dict(vals)
    candidate.update(
        {
            "repeat_index_zero_based": int(rep),
            "repeat_seed": int(seed),
            "split_sha256": split_sha256,
            "q2_provenance": q2_provenance,
            "y_train": y_train.copy(),
            "y_test": y_test.copy(),
            "y_hat_train": y_hat_train.copy(),
            "y_hat_ext": y_hat_ext.copy(),
            "gt": gt,
            "intercept": fitted["intercept"],
            "feature_names": fitted["feature_names"],
            "coefficients": np.asarray(fitted["coefficients"]).copy(),
            "importance_values": np.asarray(
                fitted["importance_values"]
            ).copy(),
            "n_obs": fitted["n_obs"],
            "p_vars": fitted["p_vars"],
            "adjusted_r2_model_df": fitted.get("adjusted_r2_model_df"),
            "adjusted_r2_residual_df": fitted.get("adjusted_r2_residual_df"),
            "adjusted_r2_proxy_type": fitted.get("adjusted_r2_proxy_type"),
            "adjusted_r2_coefficient_floor": fitted.get(
                "adjusted_r2_coefficient_floor"
            ),
            "effective_rank": fitted["effective_rank"],
            "fitted_predictor_count": fitted["fitted_predictor_count"],
            "inference_status": fitted["inference_status"],
            "std_err": fitted["std_err"],
            "f_stat": fitted["f_stat"],
            "train_sample_ids": np.asarray(train_ids).copy(),
            "test_sample_ids": np.asarray(test_ids).copy(),
            "trained_model": fitted["model"],
            "Xtr": fitted["Xtr"],
            "Xte": fitted["Xte"],
            "scaler": fitted["scaler"],
            "vip_scores": fitted["vip_scores"],
            "chosen_alpha": fitted["chosen_alpha"],
            "chosen_n_components": fitted["chosen_n_components"],
            "actual_fitted_n_components": fitted.get("actual_fitted_n_components"),
            "optimized_model_provenance": fitted.get("optimized_model_provenance", {}),
            "chosen_tree": fitted["chosen_tree"],
            "deployment_tuning_provenance": fitted.get(
                "tuning_provenance", {}
            ),
            "mean_centering_mean": fitted["mean_centering_mean"],
            "n_outliers": n_outliers,
            "outlier_diagnostic_status": outlier_diagnostic_status,
            "outlier_diagnostic_summary": outlier_diagnostic_summary,
            "outlier_diagnostic_error": outlier_diagnostic_error,
            "selection": fitted["selection"],
            "X_train_base": X_train_base.copy(),
            "train_groups": fitted.get("training_groups"),
            "train_group_labels": (
                None
                if train_group_labels is None
                else np.asarray(train_group_labels, dtype=object).copy()
            ),
            "test_groups": (
                None
                if test_groups is None
                else np.asarray(test_groups, dtype=int).copy()
            ),
            "test_group_labels": (
                None
                if test_group_labels is None
                else np.asarray(test_group_labels, dtype=object).copy()
            ),
            "model_warnings": model_warnings,
            "independence_diagnostics": independence_diagnostics,
            "importance_basis": fitted.get("importance_basis"),
            "stepwise_fallback_used": False,
            "stepwise_intercept_only": fitted.get("stepwise_intercept_only", False),
            "stepwise_no_supported_predictor_reason": fitted.get("stepwise_no_supported_predictor_reason", ""),
            "calibration_domain": fitted.get("calibration_domain"),
            "X_test_base": X_test_base.copy(),
            "base_feature_names": np.asarray(
                base_names, dtype=object
            ).copy(),
        }
    )

    return candidate, vals


def _execute_repeat_fit(name, X_train_base, y_train, X_test_base, ui, seed, base_names, deployment_selection_cache, q2_selection_cache, train_groups, is_fast, rep):
    q2_provenance = {}
    _notify_stage("Fitting deployment pipeline")
    with warnings.catch_warnings(record=True) as caught_warnings:
        warnings.simplefilter("always")
        fitted = fit_model_pipeline(
            name,
            X_train_base,
            y_train,
            X_test_base,
            ui,
            seed,
            feature_names_all=base_names,
            selection_cache=deployment_selection_cache,
            groups_train=train_groups,
        )
        y_hat_train = fitted["y_hat_train"]
        y_hat_ext = fitted["y_hat_eval"]
        q2_cv = evaluate_nested_q2(
            name,
            X_train_base,
            y_train,
            ui,
            seed=seed + 1000,
            cv_folds=3 if is_fast else 5,
            feature_names_all=base_names,
            selection_cache=q2_selection_cache,
            groups=train_groups,
            provenance=q2_provenance,
        )
    model_warnings = _warning_dicts(caught_warnings, rep)

    return fitted, y_hat_train, y_hat_ext, q2_cv, q2_provenance, model_warnings



def build_scramble_scope_metadata(m_name, mode, res, folds):
    """Describe exactly which adaptive steps are repeated by a Y-scramble."""
    fixed = not str(mode).startswith("Full")
    frozen = {
        "model_family": m_name,
        "selected_features": [str(value) for value in res.get("feature_names", [])],
        "hyperparameters_from_observed_y_representative_fit": {
            "alpha": res.get("chosen_alpha"),
            "n_components": res.get("chosen_n_components"),
            "actual_fitted_n_components": res.get("actual_fitted_n_components"),
            "tree": res.get("chosen_tree"),
        },
        "representative_repeat_zero_based": res.get(
            "representative_repeat_index_zero_based"
        ),
    }
    if fixed:
        return _json_safe(
            {
                "procedure": "fixed_specification_conditional",
                "inference_scope": (
                    "Conditional on the observed-y representative fit's selected features "
                    "and hyperparameters; not a permutation test of the full adaptive "
                    "feature-selection/tuning pipeline."
                ),
                "frozen_observed_y_specification": frozen,
                "starting_matrix": (
                    "res['Xtr'] from the prespecified representative deployment fit "
                    "(already selected/preprocessed and deployment-scaled)"
                ),
                "steps_repeated_for_each_permutation": [
                    "response permutation under the recorded exchangeability design",
                    "cross-validation fold construction",
                    "StandardScaler refit on each permutation-fold training partition",
                    "model refit with the frozen model family/features/hyperparameters",
                ],
                "steps_not_repeated_for_each_permutation": [
                    "adaptive feature selection",
                    "Stepwise predictor selection",
                    "hyperparameter tuning",
                    "representative-repeat selection",
                ],
                "requested_outer_folds": int(folds),
                "recommended_default_for_confirmatory_pipeline_assessment": False,
            }
        )
    return _json_safe(
        {
            "procedure": "full_adaptive_pipeline",
            "inference_scope": (
                "Permutation assessment of the complete adaptive nested-Q2 pipeline, "
                "including training-fold feature selection, Stepwise selection, scaling "
                "and hyperparameter tuning. Exchangeability and Monte Carlo limitations "
                "still apply; this is not external biological validation."
            ),
            "starting_matrix": (
                "res['X_train_base'] with res['base_feature_names'], before adaptive "
                "feature selection and model-specific deployment transformation"
            ),
            "steps_repeated_for_each_permutation": [
                "response permutation under the recorded exchangeability design",
                "nested outer/inner fold construction",
                "feature selection and Stepwise selection on each applicable training fold",
                "preprocessing and scaling on each training fold",
                "hyperparameter tuning and model refit",
            ],
            "observed_y_representative_specification_for_traceability_only": frozen,
            "requested_outer_folds": int(folds),
            "recommended_default_for_confirmatory_pipeline_assessment": True,
        }
    )


def _fixed_specification_q2(m_name, res, folds, seed_q, groups, yvec):
    X = np.asarray(res["Xtr"], dtype=float)
    yv = np.asarray(yvec, dtype=float)
    pred = np.zeros_like(yv)
    for tr, va in _cv_splits(X, yv, folds, seed_q, groups):
        _check_cancel()
        if X.shape[1] == 0:
            a, b = X[tr], X[va]
            model = InterceptOnlyRegressor()
        else:
            scaler = StandardScaler()
            a, b = scaler.fit_transform(X[tr]), scaler.transform(X[va])
            model = LinearRegression() if "Stepwise" in m_name else _make_model(
                m_name, alpha=res.get("chosen_alpha"),
                n_components=res.get("chosen_n_components"), tree=res.get("chosen_tree"),
            )
        model.fit(a, yv[tr])
        pred[va] = np.asarray(model.predict(b)).ravel()
    return float(r2_score(yv, pred)) if np.std(yv) > 0 else float("nan")


def _scramble_statistic(m_name, mode, res, folds, seed_q, groups, yvec):
    if not mode.startswith("Full"):
        return _fixed_specification_q2(m_name, res, folds, seed_q, groups, yvec)
    return evaluate_nested_q2(
        m_name, res["X_train_base"], yvec, res["ui_snapshot"], seed=seed_q,
        cv_folds=folds, feature_names_all=res["base_feature_names"],
        selection_cache={}, groups=groups,
    )


def _collect_scramble_null(m_name, mode, nperm, res, folds, seed_q, groups, design, progress_callback):
    values, failures = [], []
    applied_design = None
    for i in range(nperm):
        _check_cancel()
        yscr, applied_design = _permute_response(res["y_train"], groups=groups, seed=10000 + i, design=design)
        try:
            value = _scramble_statistic(m_name, mode, res, folds, seed_q, groups, yscr)
            if not np.isfinite(value):
                raise ValueError("Undefined R²")
            values.append(float(value))
        except _RunCancelled:
            raise
        except Exception as exc:
            failures.append(str(exc))
        progress_callback(i + 1, nperm)
    return values, failures, applied_design


def _progress_update(callback, done, total, message):
    if callback is not None:
        callback(done, total, message)


def _pairwise_design_valid(detailed_results, names):
    if not names:
        return False
    if all(detailed_results[n].get("n_repeats", 1) == 1 for n in names):
        return True
    ids0 = np.asarray(detailed_results[names[0]].get("test_sample_ids"))
    return all(np.array_equal(np.asarray(detailed_results[n].get("test_sample_ids")), ids0) for n in names[1:])


def _base_pair_record(model_a, model_b):
    return {
        "Model_A": model_a, "Model_B": model_b, "Status": "not_evaluated",
        "Analysis_Unit": None, "N_Compared_Units": None, "N_Validation_Rows": None,
        "Wilcoxon_statistic": np.nan, "p_raw": np.nan, "Warning": "", "Error": "",
    }


def _undefined_pair_record(model_a, model_b, status, error, interpretation, note=""):
    rec = _base_pair_record(model_a, model_b)
    rec.update(Status=status, Error=error, Interpretation=interpretation, Note=note)
    rec.update(p_Bonferroni=np.nan, p_Holm=np.nan, p_FDR_BH=np.nan)
    rec.update({"Significant_Bonferroni_0.05": "Undefined", "Significant_Holm_0.05": "Undefined", "Significant_FDR_0.05": "Undefined"})
    return rec


def _evaluate_pair_records(detailed_results, names, log_function):
    from scipy.stats import wilcoxon
    records = []
    for i, m1 in enumerate(names):
        for m2 in names[i + 1:]:
            rec = _base_pair_record(m1, m2)
            r1, r2 = detailed_results.get(m1, {}), detailed_results.get(m2, {})
            if "y_hat_ext" not in r1 or "y_hat_ext" not in r2:
                rec.update(Status="skipped_missing_predictions", Error="One or both models have no stored external predictions.")
                records.append(rec)
                continue
            try:
                abs1, abs2, unit, n_units, n_rows = paired_absolute_error_data(r1, r2)
                rec.update(Analysis_Unit=unit, N_Compared_Units=n_units, N_Validation_Rows=n_rows)
                precision = f"Only {n_units} validation groups are available; the grouped Wilcoxon result is low-power and exploratory." if unit == "group_mean_absolute_error" and n_units < 10 else ""
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("always")
                    stat, pval = wilcoxon(abs1, abs2, zero_method="wilcox", alternative="two-sided")
                rec["Warning"] = "; ".join(part for part in (precision, *dict.fromkeys(str(item.message) for item in caught)) if part)
                rec["Wilcoxon_statistic"], rec["p_raw"] = float(stat), float(pval)
                rec["Status"] = "valid" if np.isfinite(pval) and 0.0 <= float(pval) <= 1.0 else "undefined_nonfinite_or_invalid_p"
                if rec["Status"] != "valid":
                    rec["Error"] = "Wilcoxon returned a nonfinite or out-of-range p-value."
            except (ValueError, TypeError, RuntimeError) as exc:
                rec.update(Status="skipped_error", Error=str(exc))
                log_function(f"Wilcoxon skipped: {m1} vs {m2}: {exc}")
            records.append(rec)
    return records


def _apply_pairwise_multiplicity(records):
    n_planned = len(records)
    adjustments = adjust_pairwise_pvalues([rec.get("p_raw", np.nan) for rec in records])
    n_valid = adjustments["n_valid"]
    family = f"Corrections use the {n_valid} valid completed Wilcoxon tests out of {n_planned} planned model pairs; skipped/undefined tests are excluded from the completed-test family and listed explicitly." if n_valid else "No valid completed tests; multiplicity adjustment was not performed."
    for idx, rec in enumerate(records):
        rec.update(N_Pairs_Planned=n_planned, N_Tests_Valid=n_valid, N_Tests_Excluded=n_planned - n_valid, Multiplicity_Family=family)
        if not adjustments["valid_mask"][idx]:
            rec.update(p_Bonferroni=np.nan, p_Holm=np.nan, p_FDR_BH=np.nan)
            rec.update({"Significant_Bonferroni_0.05": "Undefined", "Significant_Holm_0.05": "Undefined", "Significant_FDR_0.05": "Undefined"})
            rec["Interpretation"] = "No valid pairwise inference was produced; see Status and Error."
            continue
        for key, source in (("p_Bonferroni", "bonferroni"), ("p_Holm", "holm"), ("p_FDR_BH", "bh")):
            rec[key] = adjustments[source][idx]
        rec["Significant_Bonferroni_0.05"] = "Yes" if rec["p_Bonferroni"] < 0.05 else "No"
        rec["Significant_Holm_0.05"] = "Yes" if rec["p_Holm"] < 0.05 else "No"
        rec["Significant_FDR_0.05"] = "Yes" if rec["p_FDR_BH"] < 0.05 else "No"
        rec["Interpretation"] = "Exploratory post-model-selection comparison; not confirmatory independent validation."
    return n_planned, n_valid


def _feature_importance_export_rows(detailed_results):
    rows = []
    for name, res in detailed_results.items():
        feats = res.get("feature_names", [])
        coefs = res.get("importance_values", res.get("coefficients", []))
        raw_coefs, vip = res.get("coefficients", []), res.get("vip_scores")
        for i, (feature, coefficient) in enumerate(zip(feats, coefs)):
            raw = raw_coefs[i] if i < len(raw_coefs) else np.nan
            row = {
                "Model": name, "Feature": str(feature),
                "Importance_or_standardized_value": float(coefficient) if np.isfinite(coefficient) else np.nan,
                "Abs_Value": float(abs(coefficient)) if np.isfinite(coefficient) else np.nan,
                "Equation_coefficient_raw_units": float(raw) if name in _LINEAR_MODELS and np.isfinite(raw) else np.nan,
                "Importance_basis": res.get("importance_basis") or "unavailable",
            }
            if vip is not None and i < len(vip):
                row["VIP"] = float(vip[i]) if np.isfinite(vip[i]) else np.nan
            rows.append(row)
    return rows


def _export_successful_model_tables(app, writer, n_boot):
    results = app.detailed_results
    _write_excel_table(pd.DataFrame(build_summary_rows(results)), writer, "Summary_and_Validation")
    _write_excel_table(pd.DataFrame(build_ci_rows(results, n_boot, bootstrap_external_intervals)), writer, "External_CI_Representative")
    _write_excel_table(pd.DataFrame(build_methods_rows(results, n_boot)), writer, "Methods")
    _write_excel_table(pd.DataFrame(build_equation_rows(results, _LINEAR_MODELS)), writer, "Model_Equations")
    diagnostics = [row for name, result in results.items() for row in build_statistical_check_rows(name, result)]
    _write_excel_table(pd.DataFrame(diagnostics), writer, "Model_Statistical_Checks")


def _export_prediction_provenance_tables(app, writer):
    results = app.detailed_results
    _write_excel_table(pd.DataFrame(build_value_rows(results, "calibration")), writer, "Calibration_Values")
    _write_excel_table(pd.DataFrame(build_value_rows(results, "validation")), writer, "Validation_Values")
    groups = build_group_membership_rows(results)
    if groups:
        _write_excel_table(pd.DataFrame(groups), writer, "Group_Membership")
    for sheet_name, rows in build_provenance_tables(results).items():
        _write_excel_table(pd.DataFrame(rows), writer, sheet_name)


def _export_selection_comparison_tables(app, writer):
    results = app.detailed_results
    importances = _feature_importance_export_rows(results)
    if importances:
        _write_excel_table(pd.DataFrame(importances), writer, "Feature_Importances")
    selection = build_calibration_selection_rows(results)
    if selection:
        _write_excel_table(pd.DataFrame(selection), writer, "Calibration_Model_Selection")
    _write_excel_table(pd.DataFrame(build_final_evaluation_protocol_rows(results)), writer, "Final_Evaluation_Protocol")
    comparison = build_comparison_rows(results)
    if comparison:
        frame = pd.DataFrame(comparison)
        _write_excel_table(frame, writer, "Model_Comparison")
        app._export_pairwise_sheet(writer, frame)


def _run_metadata_for_export(app):
    if app.detailed_results:
        return next(iter(app.detailed_results.values()), {}).get("run_metadata", {})
    return getattr(app, "_last_run_metadata", {})


def _export_report_sidecar(app, file_path, writer, metadata):
    if app.detailed_results:
        sidecar = build_provenance_sidecar(app.detailed_results)
    else:
        sidecar = {"schema": "RAP_FAILED_RUN_1", "run_metadata": _json_safe(metadata), "interpretation": "All requested model families failed; no predictive metrics were fabricated."}
    sidecar["excel_overflow"] = _excel_overflow_sidecar(writer, file_path)
    path = Path(file_path).with_suffix(".provenance.json")
    path.write_text(json.dumps(sidecar, ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8")
    return path


def _failed_model_row(name):
    return (name, *("Undefined" for _ in range(8)), "✗ Failed")


def _model_failure_record(
    name, exc, repeat_index, n_repeats, completed_repeats=0,
    partial_repeat_provenance=None,
):
    import traceback
    partial = list(partial_repeat_provenance or [])
    completed = int(completed_repeats)
    return {
        "Model": str(name),
        "Status": "failed",
        "Failed_Repeat_Zero_Based": int(repeat_index),
        "Requested_Repeats": int(n_repeats),
        "Completed_Repeats": completed,
        "Attempted_Repeats": int(min(int(n_repeats), int(repeat_index) + 1)),
        "Unattempted_Repeats": int(max(0, int(n_repeats) - int(repeat_index) - 1)),
        "Exception_Type": type(exc).__name__,
        "Error": str(exc),
        "Traceback_Tail": traceback.format_exc()[-4000:],
        "Partial_Repeat_Provenance": partial,
        "Partial_Repeat_Provenance_JSON": json.dumps(
            _json_safe(partial), ensure_ascii=False, allow_nan=False
        ),
        "Metric_Policy": (
            f"Model incomplete after {completed} successful repeat(s); no partial metric "
            "is presented as a completed model result or replaced by zero. Successful-repeat "
            "provenance is retained for diagnosis; successful models continue."
        ),
    }


def build_model_execution_status_rows(run_metadata):
    """Export all requested model outcomes, including all-failed runs."""
    return list(run_metadata.get("model_execution_status", []))


class RegressionAnalyzerApp:
    def __init__(self, root):
        self.root = root
        self.root.title(
            f"Regression Analyzer Pro — Scientific Remediation {APP_VERSION}"
        )
        self.root.geometry("1350x850")

        self.setup_data = None
        self.detailed_results = {}
        self._run_in_progress = False
        self._cancel_event = None
        self.session_log = []  # list of (timestamp, message) for reproducibility
        self._last_scramble_report = None

        style = ttk.Style()
        try:
            style.theme_use("clam")
        except Exception:
            pass

        main_frame = ttk.Frame(root, padding=10)
        main_frame.pack(fill=tk.BOTH, expand=True)

        title_lbl = ttk.Label(
            main_frame, text="Regression Analyzer Pro", font=("Arial", 16, "bold")
        )
        title_lbl.pack(anchor="w", pady=5)

        control_frame = ttk.LabelFrame(
            main_frame, text="⚙️ Configuration & Execution", padding=10
        )
        control_frame.pack(fill=tk.X, pady=5)

        # Row 1: Load + preprocessing + feature selection
        row1 = ttk.Frame(control_frame)
        row1.pack(fill=tk.X, pady=(0, 4))

        self.load_button = ttk.Button(
            row1, text="📂 Load Data & Setup", command=self.load_wizard
        )
        self.load_button.pack(side=tk.LEFT, padx=5)

        ttk.Label(row1, text="Preprocessing:").pack(side=tk.LEFT, padx=(15, 2))
        self.prep_var = tk.StringVar(value="Raw")
        ttk.Label(row1, text="Raw (fixed)", width=20).pack(side=tk.LEFT, padx=5)

        ttk.Label(row1, text="Feature selection:").pack(side=tk.LEFT, padx=(15, 2))
        self.feat_sel_var = tk.StringVar(value="None")
        feat_cb = ttk.Combobox(
            row1,
            textvariable=self.feat_sel_var,
            values=["None", "VIP (PLS)", "Correlation", "Interval (block-based)"],
            width=16,
            state="readonly",
        )
        feat_cb.pack(side=tk.LEFT, padx=5)
        feat_cb.bind(
            "<<ComboboxSelected>>",
            lambda e: self._log(
                f"Feature selection changed to: {self.feat_sel_var.get()}"
            ),
        )

        self.extended_tree_grid_var = tk.BooleanVar(value=False)
        self.n_boot_var = tk.StringVar(value="2000")
        self.rmsec_tolerance_var = tk.StringVar(value="")
        self.rmsep_tolerance_var = tk.StringVar(value="")
        self.extended_tree_grid_cb = ttk.Checkbutton(
            row1,
            text="Extended tree grid (Full speed)",
            variable=self.extended_tree_grid_var,
            command=lambda: self._log(
                f"Extended tree grid set to: {self.extended_tree_grid_var.get()}"
            ),
        )
        self.extended_tree_grid_cb.pack(side=tk.LEFT, padx=(10, 2))

        ttk.Label(row1, text="Speed:").pack(side=tk.LEFT, padx=(12, 2))
        self.speed_mode_var = tk.StringVar(value="Fast")
        speed_cb = ttk.Combobox(
            row1,
            textvariable=self.speed_mode_var,
            values=["Fast", "Full"],
            width=6,
            state="readonly",
        )
        speed_cb.pack(side=tk.LEFT, padx=2)
        speed_cb.bind("<<ComboboxSelected>>", lambda e: self._on_speed_change())
        self._on_speed_change()  # set the initial checkbox state

        # Row 2: Main actions
        row2 = ttk.Frame(control_frame)
        row2.pack(fill=tk.X, pady=(2, 0))

        self.run_button = ttk.Button(
            row2, text="🚀 Run Models", command=self.run_models
        )
        self.run_button.pack(side=tk.LEFT, padx=5)
        ttk.Label(row2, text="CI boot:").pack(side=tk.LEFT, padx=(10, 2))
        ttk.Entry(row2, textvariable=self.n_boot_var, width=6).pack(
            side=tk.LEFT, padx=2
        )
        ttk.Button(row2, text="📥 Export Excel Report", command=self.export_excel).pack(
            side=tk.LEFT, padx=5
        )
        ttk.Button(row2, text="💾 Save Model", command=self.save_model).pack(
            side=tk.LEFT, padx=5
        )
        ttk.Button(row2, text="🔮 Predict New", command=self.predict_new_samples).pack(
            side=tk.LEFT, padx=5
        )
        ttk.Button(
            row2, text="📋 Export Importances", command=self.export_importances
        ).pack(side=tk.LEFT, padx=5)

        # Optional response-unit acceptance limits; statistical screens remain separate.
        quality_row = ttk.LabelFrame(
            main_frame,
            text="Optional application error limits (response units; blank = descriptive only)",
            padding=4,
        )
        quality_row.pack(fill=tk.X, pady=(0, 5))
        ttk.Label(quality_row, text="RMSEC ≤").pack(side=tk.LEFT, padx=(4, 2))
        ttk.Entry(quality_row, textvariable=self.rmsec_tolerance_var, width=9).pack(side=tk.LEFT)
        ttk.Label(quality_row, text="RMSEP ≤").pack(side=tk.LEFT, padx=(12, 2))
        ttk.Entry(quality_row, textvariable=self.rmsep_tolerance_var, width=9).pack(side=tk.LEFT)
        ttk.Label(
            quality_row,
            text="These are user/domain requirements, not universal statistical thresholds.",
        ).pack(side=tk.LEFT, padx=12)

        # Dedicated figures row — always visible
        figures_row = ttk.LabelFrame(main_frame, text="📈 Figures", padding=6)
        figures_row.pack(fill=tk.X, pady=(0, 5))

        ttk.Button(
            figures_row, text="📈 Predicted vs Actual", command=self.open_plotter
        ).pack(side=tk.LEFT, padx=5)
        ttk.Button(
            figures_row, text="🧬 SHAP Figure", command=self.generate_shap_plot
        ).pack(side=tk.LEFT, padx=5)
        ttk.Button(
            figures_row, text="📊 Data Overview", command=self.open_data_overview
        ).pack(side=tk.LEFT, padx=5)
        ttk.Button(
            figures_row, text="📉 Residual Plot", command=self.open_residual_plot
        ).pack(side=tk.LEFT, padx=5)

        # Tools row
        tools_row = ttk.LabelFrame(main_frame, text="🛠️ Tools & Export", padding=6)
        tools_row.pack(fill=tk.X, pady=(0, 5))

        ttk.Button(
            tools_row, text="📋 Copy Methods", command=self.copy_methods_clipboard
        ).pack(side=tk.LEFT, padx=2)
        ttk.Button(
            tools_row, text="📋 Session Log", command=self.show_session_log
        ).pack(side=tk.LEFT, padx=5)
        ttk.Button(
            tools_row, text="🔀 Y-Scramble Test", command=self.run_y_scramble
        ).pack(side=tk.LEFT, padx=5)
        ttk.Button(
            tools_row, text="📄 Export Methods Text", command=self.export_methods_text
        ).pack(side=tk.LEFT, padx=5)
        self.scramble_report_btn = ttk.Button(
            tools_row,
            text="🎲 Scramble JSON",
            command=self.save_scramble_report,
            state=tk.DISABLED,
        )
        self.scramble_report_btn.pack(side=tk.LEFT, padx=4)
        ttk.Button(tools_row, text="ℹ️ About", command=self.show_about).pack(
            side=tk.LEFT, padx=5
        )

        progress_box = ttk.LabelFrame(
            main_frame, text="⏱️ Model Run Progress", padding=6
        )
        progress_box.pack(fill=tk.X, pady=(0, 5))
        self.progress_label_var = tk.StringVar(
            value="Idle — Fast uses lighter nested Q²; Full uses larger non-tree grids and enables the optional extended tree grid."
        )
        ttk.Label(
            progress_box, textvariable=self.progress_label_var, wraplength=1080
        ).pack(anchor="w", fill=tk.X)
        progress_row = ttk.Frame(progress_box)
        progress_row.pack(fill=tk.X, pady=(4, 0))
        self.progress_bar = ttk.Progressbar(
            progress_row, orient="horizontal", mode="determinate", maximum=100
        )
        self.progress_bar.pack(side=tk.LEFT, fill=tk.X, expand=True, padx=(0, 8))
        self.elapsed_var = tk.StringVar(value="")
        ttk.Label(progress_row, textvariable=self.elapsed_var, width=20).pack(
            side=tk.LEFT
        )
        self.cancel_run_btn = ttk.Button(
            progress_row,
            text="⏹ Cancel Run",
            command=self.cancel_models,
            state=tk.DISABLED,
        )
        self.cancel_run_btn.pack(side=tk.LEFT, padx=4)

        self.notebook = ttk.Notebook(main_frame)
        self.notebook.pack(fill=tk.BOTH, expand=True, pady=10)

        # Tab 1: Results Table
        self.tab_results = ttk.Frame(self.notebook)
        self.notebook.add(self.tab_results, text="📊 Model Results & Validation")

        self.tree = ttk.Treeview(
            self.tab_results,
            columns=(
                "Model",
                "R2_Train",
                "R2_Adj",
                "RMSEC",
                "Q2_CV",
                "R2_Ext",
                "CCC_Ext",
                "RMSEP",
                "RPD",
                "Status",
            ),
            show="headings",
        )
        for col in self.tree["columns"]:
            self.tree.heading(
                col,
                text=(
                    "Averaged quality"
                    if col == "Status"
                    else ("R2_Adj (desc.)" if col == "R2_Adj" else col)
                ),
            )
            self.tree.column(col, width=110, anchor=tk.CENTER)
        self.tree.column("Model", width=160, anchor=tk.W)

        tree_scroll = ttk.Scrollbar(
            self.tab_results, orient=tk.VERTICAL, command=self.tree.yview
        )
        self.tree.configure(yscrollcommand=tree_scroll.set)
        self.tree.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        tree_scroll.pack(side=tk.RIGHT, fill=tk.Y)

        # Tab 2: Regression Equations
        self.tab_equations = ttk.Frame(self.notebook)
        self.notebook.add(
            self.tab_equations, text="📝 Regression Equations & Coefficients"
        )

        self.eq_text = scrolledtext.ScrolledText(
            self.tab_equations, wrap=tk.WORD, font=("Consolas", 10)
        )
        self.eq_text.pack(fill=tk.BOTH, expand=True, padx=5, pady=5)
        self.eq_text.insert(
            tk.END,
            "Run models to inspect complete regression equations, n, s, F, feature importances, and diagnostics here...",
        )
        self.eq_text.config(state=tk.DISABLED)

        # Tab 3: Statistics Glossary & Guide
        self.tab_glossary = ttk.Frame(self.notebook)
        self.notebook.add(self.tab_glossary, text="📖 Statistics Glossary & Guide")

        glossary_text = scrolledtext.ScrolledText(
            self.tab_glossary, wrap=tk.WORD, font=("Arial", 10)
        )
        glossary_text.pack(fill=tk.BOTH, expand=True, padx=5, pady=5)

        glossary_lines = get_glossary_lines()
        glossary_text.insert(tk.END, "\n".join(glossary_lines))
        glossary_text.config(state=tk.DISABLED)

        # Tab 4: Program Description & Developer (can be left by switching tabs)
        self.tab_about = ttk.Frame(self.notebook)
        self.notebook.add(self.tab_about, text="ℹ️ About / Program Info")

        about_text = scrolledtext.ScrolledText(
            self.tab_about, wrap=tk.WORD, font=("Arial", 10)
        )
        about_text.pack(fill=tk.BOTH, expand=True, padx=5, pady=5)
        about_lines = get_about_lines()
        about_text.insert(tk.END, "\n".join(about_lines))
        about_text.config(state=tk.DISABLED)

        self.status_var = tk.StringVar(
            value="Ready. Click 'Load Data & Setup' to begin."
        )
        status_bar = ttk.Label(
            root, textvariable=self.status_var, relief=tk.SUNKEN, anchor="w"
        )
        status_bar.pack(side=tk.BOTTOM, fill=tk.X)

    def _clear_model_results(self):
        self.detailed_results = {}
        self._last_scramble_report = None
        if hasattr(self, "scramble_report_btn"):
            self.scramble_report_btn.config(state=tk.DISABLED)
        for item in self.tree.get_children():
            self.tree.delete(item)
        self.eq_text.config(state=tk.NORMAL)
        self.eq_text.delete(1.0, tk.END)
        self.eq_text.insert(
            tk.END,
            "Run models to inspect equations, coefficients and validation diagnostics here.",
        )
        self.eq_text.config(state=tk.DISABLED)

    def _log(self, message):
        """Append a timestamped entry to the session log."""
        ts = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        self.session_log.append(f"[{ts}] {message}")

    def _on_speed_change(self):
        """Fast still uses nested Q² with lighter grids; only the extended tree
        grid checkbox is Full-only."""
        speed = self.speed_mode_var.get()
        if speed == "Fast":
            self.extended_tree_grid_cb.state(["disabled"])
            self._log(
                "Speed = Fast: lighter nested Q² remains enabled; extended tree grid is Full-only"
            )
        else:
            self.extended_tree_grid_cb.state(["!disabled"])
            self._log("Speed mode set to: Full")

    def export_methods_text(self):
        """Export a plain-text Methods paragraph ready for a manuscript."""
        text = self._build_methods_text()
        if text is None:
            return
        path = filedialog.asksaveasfilename(
            defaultextension=".txt", filetypes=[("Text", "*.txt")]
        )
        if not path:
            return
        try:
            with open(path, "w", encoding="utf-8") as f:
                f.write(text)
            self._log(f"Exported Methods text to {os.path.basename(path)}")
            messagebox.showinfo(
                "Success",
                f"Methods text saved to:\n{path}\n\nYou can paste it directly into a manuscript.",
            )
        except Exception as e:
            messagebox.showerror("Error", str(e))

    def copy_methods_clipboard(self):
        """Copy the Methods text to the clipboard."""
        text = self._build_methods_text()
        if text is None:
            return
        try:
            self.root.clipboard_clear()
            self.root.clipboard_append(text)
            self.root.update()
            self._log("Copied Methods text to clipboard")
            messagebox.showinfo(
                "Success",
                "Methods text copied to clipboard.\nYou can paste it directly into a manuscript.",
            )
        except Exception as e:
            messagebox.showerror("Error", f"Could not copy to clipboard:\n{e}")

    def _build_methods_text(self):
        if not self.detailed_results:
            messagebox.showwarning(
                "Warning",
                "Please run models first; a model Methods report is not available.",
            )
            return None
        return build_methods_text(self.detailed_results)

    def show_session_log(self):
        """Display the session log in a window and allow saving it."""
        win = tk.Toplevel(self.root)
        win.title("Session Log")
        win.geometry("700x400")
        txt = scrolledtext.ScrolledText(win, wrap=tk.WORD, font=("Consolas", 9))
        txt.pack(fill=tk.BOTH, expand=True, padx=5, pady=5)
        if not self.session_log:
            txt.insert(tk.END, "(No actions recorded yet.)\n")
        else:
            txt.insert(tk.END, "\n".join(self.session_log))
        txt.config(state=tk.DISABLED)

        def save_log():
            fp = filedialog.asksaveasfilename(
                defaultextension=".txt", filetypes=[("Text", "*.txt")], parent=win
            )
            if fp:
                try:
                    with open(fp, "w", encoding="utf-8") as f:
                        f.write("\n".join(self.session_log))
                    messagebox.showinfo(
                        "Success", f"Session log saved to:\n{fp}", parent=win
                    )
                except Exception as e:
                    messagebox.showerror("Error", str(e), parent=win)

        ttk.Button(win, text="💾 Save Log", command=save_log).pack(pady=5)

    @guard_models_busy
    def load_wizard(self):
        wizard = DataSetupWizardDialog(self.root)
        self.root.wait_window(wizard)
        if wizard.result:
            self.setup_data = wizard.result
            self._clear_model_results()
            self._log(
                f"Data loaded: {self.setup_data['df_X_cal'].shape[0]} calibration samples, mode={self.setup_data['val_mode']}"
            )
            self._log(
                f"Alignment report: {self.setup_data.get('cal_alignment_report')}"
            )
            mode = self.setup_data["val_mode"]
            if mode == "split":
                rep_info = (
                    f", Repeats: {self.setup_data['random_split_repeats']}"
                    if self.setup_data["split_algo"] == "Random Split"
                    else ""
                )
                msg = f"Calibration loaded: {self.setup_data['df_X_cal'].shape[0]} samples. Split: {self.setup_data['split_algo']} ({int(self.setup_data['test_size']*100)}% test{rep_info})."
            else:
                msg = f"Calibration loaded: {self.setup_data['df_X_cal'].shape[0]} samples. Separate Test loaded: {self.setup_data['df_X_ext'].shape[0]} samples."
            self.status_var.set(msg)
            messagebox.showinfo(
                "Success", "Data and validation setup completed successfully!"
            )

    def _show_model_selection_dialog(self, n_samples, n_train_est, n_train_groups_est=None):
        """Heuristic model advice governed by independent groups when supplied."""
        advice_n = n_train_est if n_train_groups_est is None else min(n_train_est, n_train_groups_est)
        dialog = tk.Toplevel(self.root)
        dialog.title("Select Models to Run")
        dialog.geometry("620x680")
        dialog.transient(self.root)
        dialog.grab_set()

        result = {"models": None}

        main = ttk.Frame(dialog, padding=12)
        main.pack(fill=tk.BOTH, expand=True)

        # Sample size info + advice
        advice_frame = ttk.LabelFrame(main, text="Heuristic Sample-Size Advice (not a power analysis)", padding=8)
        advice_frame.pack(fill=tk.X, pady=(0, 10))

        ttk.Label(
            advice_frame,
            text=f"Calibration samples (n): {n_samples}",
            font=("Arial", 10, "bold"),
        ).pack(anchor="w")
        ttk.Label(
            advice_frame,
            text=f"Estimated training samples: ~{n_train_est}",
            font=("Arial", 9),
        ).pack(anchor="w")

        if n_train_groups_est is not None:
            ttk.Label(
                advice_frame,
                text=f"Estimated independent training groups: ~{n_train_groups_est}; grouped advice uses min(rows, groups).",
                font=("Arial", 9, "bold"), foreground="darkred", wraplength=560,
            ).pack(anchor="w")

        # Transparent heuristics only; grouped designs use independent-group count.
        if advice_n < 30:
            rec = (
                "⚠️ Very small sample size.\n"
                "Recommended: PLSR, PCR, Ridge, ElasticNet.\n"
                "Stepwise MLR is available but usually less stable than ElasticNet/PLSR here.\n"
                "Avoid: Random Forest, Extra Trees, Gradient Boosting, MLP, Gaussian Process."
            )
            color = "darkred"
        elif advice_n < 60:
            rec = (
                "⚠️ Small sample size.\n"
                "Recommended: PLSR, PCR, Ridge, Lasso, ElasticNet, Stepwise MLR.\n"
                "Use with caution: SVR, kNN.\n"
                "Avoid or limit: Tree ensembles and MLP."
            )
            color = "darkorange"
        elif advice_n < 150:
            rec = (
                "✅ Moderate sample size.\n"
                "Most models are reasonable. Prefer PLSR / PCR / regularized linear models first.\n"
                "Tree models and SVR can be tried. MLP still risky if features >> samples."
            )
            color = "darkgreen"
        else:
            rec = (
                "✅ Good sample size.\n"
                "All models can be considered. Ensemble methods and MLP become more reliable.\n"
                "Still useful to compare against PLSR / PCR as baseline."
            )
            color = "darkgreen"

        # Explicit warning and default-off for Stepwise on very small n.
        # NOTE: this must be appended BEFORE the Label below is created,
        # otherwise the extra text is silently discarded.
        if advice_n < 40:
            rec += (
                "\n\n⚠️ Stepwise MLR is unchecked by default. "
                "It uses a per-predictor extra BIC penalty and, for 12<=n<50, a CV gate; "
                "ElasticNet/PLSR are still more stable on small n. You may force Stepwise on if needed."
            )

        ttk.Label(
            advice_frame, text=rec, foreground=color, justify="left", wraplength=560
        ).pack(anchor="w", pady=4)
        ttk.Label(
            advice_frame,
            text="These sample-size bands are practical heuristics, not validated power calculations or universal model cutoffs.",
            foreground="#555555", wraplength=560,
        ).pack(anchor="w")

        if self.speed_mode_var.get() == "Fast":
            ttk.Label(
                main,
                text="⚡ Speed = Fast: PLSR/PCR search at most 2 components "
                "even though the model names show the theoretical maximum (5).\n"
                "Fast uses 3-fold nested Q² with coarse inner tuning for every tunable model; trees use training-only holdouts when n>=10 and fixed defaults without tuning below n=10.",
                foreground="darkorange",
                wraplength=560,
            ).pack(anchor="w", pady=(0, 6))

        # Model selection
        sel_frame = ttk.LabelFrame(main, text="Select Models", padding=8)
        sel_frame.pack(fill=tk.BOTH, expand=True)

        all_models = list(MODEL_NAMES)

        # Pre-select recommended ones
        recommended = set()
        if advice_n < 30:
            recommended = {"PLSR (5 LV max)", "PCR (5 PC + OLS)", "Ridge", "ElasticNet"}
        elif advice_n < 40:
            recommended = {
                "PLSR (5 LV max)",
                "PCR (5 PC + OLS)",
                "Ridge",
                "Lasso",
                "ElasticNet",
            }
        elif advice_n < 60:
            recommended = {
                "PLSR (5 LV max)",
                "PCR (5 PC + OLS)",
                "Ridge",
                "Lasso",
                "ElasticNet",
                "Stepwise MLR",
            }
        else:
            recommended = set(all_models)  # all ok, but user can deselect

        vars_dict = {}
        for m in all_models:
            var = tk.BooleanVar(value=(m in recommended))
            vars_dict[m] = var
            cb = ttk.Checkbutton(sel_frame, text=m, variable=var)
            cb.pack(anchor="w", pady=1)

        btn_frame = ttk.Frame(main)
        btn_frame.pack(fill=tk.X, pady=10)

        def select_all():
            for v in vars_dict.values():
                v.set(True)

        def select_recommended():
            for m, v in vars_dict.items():
                v.set(m in recommended)

        def on_ok():
            chosen = [m for m, v in vars_dict.items() if v.get()]
            if not chosen:
                messagebox.showwarning(
                    "Warning", "Please select at least one model.", parent=dialog
                )
                return
            result["models"] = chosen
            dialog.destroy()

        def on_cancel():
            dialog.destroy()

        ttk.Button(btn_frame, text="Select All", command=select_all).pack(
            side=tk.LEFT, padx=4
        )
        ttk.Button(
            btn_frame, text="Select Recommended", command=select_recommended
        ).pack(side=tk.LEFT, padx=4)
        ttk.Button(btn_frame, text="Cancel", command=on_cancel).pack(
            side=tk.RIGHT, padx=4
        )
        ttk.Button(btn_frame, text="Run Selected Models", command=on_ok).pack(
            side=tk.RIGHT, padx=4
        )

        dialog.wait_window()
        return result["models"]

    def run_models(self):
        if self._run_in_progress:
            messagebox.showinfo(
                "Models running",
                "A model run is already in progress. Watch its progress or press Cancel.",
                parent=self.root,
            )
            return
        if not self.setup_data:
            messagebox.showwarning(
                "Warning", "Please load data and set up validation first!"
            )
            return
        n_samples = len(self.setup_data["df_X_cal"])
        n_train_est = (
            int(n_samples * (1 - self.setup_data["test_size"]))
            if self.setup_data["val_mode"] == "split"
            else n_samples
        )
        raw_group_labels = self.setup_data.get("cal_groups")
        n_train_groups_est = None
        if raw_group_labels is not None:
            n_groups = len(np.unique(np.asarray(raw_group_labels, dtype=object).ravel()))
            group_fraction = (
                1.0 - self.setup_data["test_size"]
                if self.setup_data["val_mode"] == "split" else 1.0
            )
            n_train_groups_est = max(1, int(np.floor(n_groups * group_fraction)))
        selected_models = self._show_model_selection_dialog(
            n_samples, n_train_est, n_train_groups_est
        )
        if not selected_models:
            return
        speed = self.speed_mode_var.get()
        tolerances = {}
        try:
            for key, variable in (
                ("rmsec_tolerance", self.rmsec_tolerance_var),
                ("rmsep_tolerance", self.rmsep_tolerance_var),
            ):
                text = variable.get().strip()
                if text:
                    value = float(text)
                    if not np.isfinite(value) or value < 0:
                        raise ValueError(f"{key} must be finite and non-negative.")
                    tolerances[key] = value
                else:
                    tolerances[key] = None
        except ValueError as exc:
            messagebox.showwarning(
                "Application error limits",
                f"Enter blank or a finite non-negative response-unit tolerance. {exc}",
                parent=self.root,
            )
            return
        ui_snapshot = {
            "is_fast": speed == "Fast",
            "speed_mode": speed,
            "prep_method": self.prep_var.get(),
            "feat_method": self.feat_sel_var.get(),
            "extended_tree_grid": self.extended_tree_grid_var.get(),
            **tolerances,
        }
        self._ui_snapshot = dict(ui_snapshot)
        self._run_in_progress = True
        self._cancel_event = threading.Event()
        self._run_start_time = time.perf_counter()
        self._model_queue = queue.Queue()
        self.load_button.config(state=tk.DISABLED)
        self.run_button.config(state=tk.DISABLED)
        self.cancel_run_btn.config(state=tk.NORMAL)
        self.progress_bar.config(value=0, maximum=100)
        self.progress_label_var.set(
            f"Starting {len(selected_models)} model(s) in {speed} mode — the window remains responsive."
        )
        self.elapsed_var.set("Elapsed: 0.0 s")
        self.status_var.set(
            "Models running in background — live progress is shown above the results tabs."
        )
        self._log(
            f"Model run started: {selected_models}; speed={speed}; preprocessing={ui_snapshot['prep_method']}; feature selection={ui_snapshot['feat_method']}"
        )
        self.root.update_idletasks()
        threading.Thread(
            target=self._models_worker,
            args=(list(selected_models), ui_snapshot, self._cancel_event),
            name="RegressionAnalyzerWorker",
            daemon=True,
        ).start()
        self.root.after(100, self._poll_model_queue)

    def _models_worker(self, selected_models, ui_snapshot, cancel_event):
        global _ACTIVE_CANCEL_EVENT, _STAGE_HOOK
        started = time.perf_counter()
        _ACTIVE_CANCEL_EVENT = cancel_event
        _STAGE_HOOK = lambda message: self._model_queue.put(("stage", message))

        def progress_cb(done, total, message):
            self._model_queue.put(("progress", (done, total, message)))

        try:
            from threadpoolctl import threadpool_limits

            with threadpool_limits(limits=1):
                detailed_results, rows, equations_report = self._run_models_core(
                    selected_models, ui_snapshot, progress_cb=progress_cb
                )
            self._model_queue.put(
                (
                    "done",
                    (
                        detailed_results,
                        rows,
                        equations_report,
                        time.perf_counter() - started,
                    ),
                )
            )
        except _RunCancelled:
            self._model_queue.put(("cancelled", time.perf_counter() - started))
        except Exception as exc:
            import traceback

            self._model_queue.put(
                (
                    "error",
                    (str(exc), traceback.format_exc(), time.perf_counter() - started),
                )
            )
        finally:
            _STAGE_HOOK = None
            _ACTIVE_CANCEL_EVENT = None
            _set_stage_context("")

    def _poll_model_queue(self):
        if not self._run_in_progress:
            return
        terminal = False
        try:
            while True:
                kind, payload = self._model_queue.get_nowait()
                if kind == "progress":
                    done, total, message = payload
                    self.progress_bar.config(value=100.0 * done / max(1, total))
                    self.progress_label_var.set(f"{message}  ({done}/{total})")
                elif kind == "stage":
                    self.progress_label_var.set(payload)
                elif kind == "done":
                    self._apply_finished_models(*payload)
                    terminal = True
                    break
                elif kind == "cancelled":
                    self._finish_cancelled_models(payload)
                    terminal = True
                    break
                elif kind == "error":
                    self._finish_failed_models(*payload)
                    terminal = True
                    break
        except queue.Empty:
            pass
        except Exception as exc:
            self._finish_failed_models(
                str(exc),
                "GUI progress-queue error",
                time.perf_counter() - self._run_start_time,
            )
            return
        if terminal:
            return
        self.elapsed_var.set(
            f"Elapsed: {time.perf_counter() - self._run_start_time:.1f} s"
        )
        self.root.after(100, self._poll_model_queue)

    def cancel_models(self):
        if not self._run_in_progress or self._cancel_event is None:
            return
        self._cancel_event.set()
        self.cancel_run_btn.config(state=tk.DISABLED)
        self.progress_label_var.set(
            "Cancel requested — stopping at the next model/grid/fold checkpoint…"
        )
        self.status_var.set("Cancelling model run…")

    def _reset_model_run_controls(self):
        self._run_in_progress = False
        self.load_button.config(state=tk.NORMAL)
        self.run_button.config(state=tk.NORMAL)
        self.cancel_run_btn.config(state=tk.DISABLED)

    def _apply_finished_models(self, detailed_results, rows, equations_report, elapsed):
        self.detailed_results = detailed_results
        self._last_scramble_report = None
        self.scramble_report_btn.config(state=tk.DISABLED)
        for item in self.tree.get_children():
            self.tree.delete(item)
        for row in rows:
            self.tree.insert("", tk.END, values=row)
        self.eq_text.config(state=tk.NORMAL)
        self.eq_text.delete(1.0, tk.END)
        self.eq_text.insert(tk.END, "".join(equations_report))
        self.eq_text.config(state=tk.DISABLED)
        self._reset_model_run_controls()
        self.progress_bar.config(value=100)
        failed_count = len(getattr(self, "_last_run_metadata", {}).get("failed_models", {}))
        self.progress_label_var.set(
            f"Finished {len(detailed_results)} successful model(s); {failed_count} failed. "
            "Successful results/equations are ready; failure records are retained."
        )
        self.elapsed_var.set(f"Completed in {elapsed:.1f} s")
        mode = self._ui_snapshot.get("speed_mode", "Full")
        self.status_var.set(
            f"Run finished ({mode}): {len(detailed_results)} succeeded; {failed_count} failed; {elapsed:.1f} s."
        )
        self._log(
            f"Models finished in {elapsed:.1f} s ({mode}): {list(detailed_results.keys())}"
        )

    def _finish_cancelled_models(self, elapsed):
        self._reset_model_run_controls()
        self.progress_label_var.set(
            "Run cancelled. Previous completed results (if any) were left unchanged."
        )
        self.elapsed_var.set(f"Cancelled after {elapsed:.1f} s")
        self.status_var.set("Model run cancelled. Ready for a new run.")
        self._log(f"Model run cancelled by user after {elapsed:.1f} s")

    def _finish_failed_models(self, message, traceback_text, elapsed):
        self._reset_model_run_controls()
        self.progress_label_var.set(
            "Model run stopped because of an error. Previous results were not replaced."
        )
        self.elapsed_var.set(f"Stopped after {elapsed:.1f} s")
        self.status_var.set("Error during model run.")
        self._log(f"Model run failed after {elapsed:.1f} s: {message}")
        self._log("Model run traceback:\n" + (traceback_text or "unavailable"))
        messagebox.showerror(
            "Execution Error",
            f"{message}\n\n{(traceback_text or '')[-2500:]}",
            parent=self.root,
        )

    def _models_busy_guard(self):
        if getattr(self, "_run_in_progress", False):
            messagebox.showinfo(
                "Models running",
                "Models are still running. Wait for completion or press Cancel first.",
                parent=self.root,
            )
            return True
        return False

    def _run_models_core(self, selected_models, ui, progress_cb=None):
        """Compute all models without touching Tk; suitable for a background worker."""
        _check_cancel()
        run_data = _prepare_run_data(self.setup_data, ui)
        (is_fast, prep_method, feat_method_ui, extended_tree_grid_ui, val_mode,
         X_cal_proc_df, X_cal_all, y_cal_all, cal_report, cal_sample_ids,
         cal_group_labels, cal_groups, n_repeats, ext_group_labels, ext_groups,
         common_features, X_test_fixed, y_test_fixed, test_sample_ids_fixed) = run_data
        run_metadata, split_provenance_registry, q2_outer_design_registry = _build_run_metadata(
            self.setup_data, ui, selected_models, is_fast, prep_method,
            feat_method_ui, extended_tree_grid_ui, val_mode, n_repeats,
            X_cal_proc_df, X_cal_all, y_cal_all, cal_report,
            cal_group_labels, cal_groups, ext_group_labels, ext_groups,
            common_features, X_test_fixed, y_test_fixed,
        )
        self._last_run_metadata = run_metadata
        requested_outer_folds = 3 if is_fast else 5

        def q2_description(actual_folds):
            tuning = (
                "coarse inner tuning; trees use training-only holdouts when n>=10 and fixed defaults without tuning below n=10"
                if is_fast
                else "inner tuning; non-tree models use inner CV and trees use two-repeat inner CV when n>=10, with fixed defaults without tuning below n=10"
            )
            text = (
                f"Nested Q²: requested {requested_outer_folds} outer folds; "
                f"actual outer folds by repeat={list(actual_folds)}. Feature selection and "
                f"{tuning} are repeated on each outer-training fold."
            )
            if cal_groups is not None:
                text += " All outer and inner folds are group-disjoint."
            return text

        detailed_results = {}
        rows = []
        equations_report = []
        split_cache = _preflight_repeat_splits(
            self.setup_data, val_mode, n_repeats, X_cal_all, y_cal_all,
            cal_groups, is_fast,
        )
        deployment_selection_cache = {}
        q2_selection_cache = {}
        total_work = max(1, len(selected_models) * n_repeats)
        done_work = 0

        for idx_m, name in enumerate(selected_models):
            _check_cancel()
            _set_stage_context(f"{name} (model {idx_m+1}/{len(selected_models)})")
            current_repeat = 0
            repeat_provenance = []
            try:
                acc = {k: [] for k in _REPEAT_METRICS}
                representative = None
                external_best = None
                repeat_candidates = []
                all_model_warnings = []

                for rep in range(n_repeats):
                    current_repeat = rep
                    _check_cancel()
                    _set_stage_context(f"{name} — repeat {rep+1}/{n_repeats}")
                    _progress_update(
                        progress_cb, done_work, total_work,
                        f"{name} — repeat {rep+1}/{n_repeats}",
                    )
                    seed = 42 + rep
                    if val_mode == "split":
                        split_key = (
                            self.setup_data["split_algo"],
                            self.setup_data["test_size"],
                            seed,
                        )
                        train_idx, test_idx = split_cache[split_key]
                        X_train_base = X_cal_all[train_idx]
                        X_test_base = X_cal_all[test_idx]
                        y_train = y_cal_all[train_idx]
                        y_test = y_cal_all[test_idx]
                        train_ids = cal_sample_ids[train_idx]
                        test_ids = cal_sample_ids[test_idx]
                    else:
                        X_train_base = X_cal_all
                        X_test_base = X_test_fixed
                        y_train = y_cal_all
                        y_test = y_test_fixed
                        train_ids = cal_sample_ids
                        test_ids = test_sample_ids_fixed
                    base_names = X_cal_proc_df.columns
                    train_groups = (
                        None
                        if cal_groups is None
                        else (cal_groups[train_idx] if val_mode == "split" else cal_groups)
                    )
                    train_group_labels = (
                        None
                        if cal_group_labels is None
                        else (
                            cal_group_labels[train_idx]
                            if val_mode == "split"
                            else cal_group_labels
                        )
                    )
                    test_groups = (
                        (None if cal_groups is None else cal_groups[test_idx])
                        if val_mode == "split"
                        else ext_groups
                    )
                    test_group_labels = (
                        (None if cal_group_labels is None else cal_group_labels[test_idx])
                        if val_mode == "split"
                        else ext_group_labels
                    )

                    split_sha256 = _split_digest(train_ids, test_ids)
                    split_provenance_registry.setdefault(
                        split_sha256,
                        {
                            "repeat_index_zero_based": int(rep),
                            "repeat_seed": int(seed),
                            "train_sample_ids": np.asarray(train_ids, dtype=int).tolist(),
                            "test_sample_ids": np.asarray(test_ids, dtype=int).tolist(),
                        },
                    )
                    fitted, y_hat_train, y_hat_ext, q2_cv, q2_provenance, model_warnings = _execute_repeat_fit(
                        name, X_train_base, y_train, X_test_base, ui, seed,
                        base_names, deployment_selection_cache, q2_selection_cache,
                        train_groups, is_fast, rep,
                    )
                    all_model_warnings.extend(model_warnings)
                    candidate, vals = _evaluate_repeat_candidate(
                        name, X_train_base, X_test_base, y_train, y_test,
                        y_hat_train, y_hat_ext, fitted, q2_cv, rep, seed,
                        split_sha256, q2_provenance, train_ids, test_ids,
                        train_groups, train_group_labels, test_groups,
                        test_group_labels, base_names, model_warnings,
                        all_model_warnings,
                    )
                    for key, value in vals.items():
                        acc[key].append(value)
                    repeat_provenance.append(
                        {
                            "repeat_index_zero_based": int(rep),
                            "repeat_seed": int(seed),
                            "split_sha256": split_sha256,
                            "split_provenance_ref": split_sha256,
                            "metrics": {k: float(v) for k, v in vals.items()},
                            "adjusted_r2_model_df": fitted.get("adjusted_r2_model_df"),
                            "adjusted_r2_residual_df": fitted.get("adjusted_r2_residual_df"),
                            "adjusted_r2_proxy_type": fitted.get("adjusted_r2_proxy_type"),
                            "adjusted_r2_coefficient_floor": fitted.get(
                                "adjusted_r2_coefficient_floor"
                            ),
                            "ols_effective_design_rank": fitted.get("effective_rank"),
                            "fitted_predictor_count": fitted.get("fitted_predictor_count"),
                            "chosen_n_components": fitted.get("chosen_n_components"),
                            "actual_fitted_n_components": fitted.get("actual_fitted_n_components"),
                            "optimized_model_provenance": fitted.get("optimized_model_provenance", {}),
                            "q2": _compact_q2_provenance(
                                q2_provenance, q2_outer_design_registry
                            ),
                        }
                    )
                    repeat_candidates.append(candidate)
                    done_work += 1
                    _progress_update(
                        progress_cb, done_work, total_work,
                        f"Completed {done_work}/{total_work} model-repeats ({name})",
                    )

                entry, representative, external_best, q2_method = _assemble_model_result(
                    repeat_candidates, acc, n_repeats, repeat_provenance, run_metadata,
                    name, prep_method, feat_method_ui, is_fast, extended_tree_grid_ui,
                    ui, q2_description, all_model_warnings,
                )
                detailed_results[name] = entry
                run_metadata["model_execution_status"].append({
                    "Model": name, "Status": "completed",
                    "Requested_Repeats": int(n_repeats),
                    "Completed_Repeats": int(len(repeat_provenance)),
                    "Failed_Repeat_Zero_Based": None,
                    "Exception_Type": None, "Error": "", "Traceback_Tail": "",
                    "Metric_Policy": "Completed model; representative and averaged semantics retained.",
                })
                result_row, equation_report = _assemble_model_reporting(
                    name, entry, representative, repeat_provenance, n_repeats, prep_method,
                    feat_method_ui, q2_method, run_metadata,
                )
                rows.append(result_row)
                equations_report.append(equation_report)
            except _RunCancelled:
                raise
            except Exception as exc:
                failure = _model_failure_record(
                    name, exc, current_repeat, n_repeats,
                    completed_repeats=len(repeat_provenance),
                    partial_repeat_provenance=repeat_provenance,
                )
                run_metadata["model_execution_status"].append(failure)
                run_metadata["failed_models"][name] = failure
                rows.append(_failed_model_row(name))
                equations_report.append(
                    f"{'='*88}\nMODEL FAILED: {name}\n"
                    f"Exception: {type(exc).__name__}: {exc}\n"
                    "No result/metric was fabricated. Other selected models continued.\n"
                    f"{'='*88}\n"
                )
                done_work = max(done_work, (idx_m + 1) * n_repeats)
                _progress_update(
                    progress_cb, done_work, total_work,
                    f"{name} failed; continuing remaining models",
                )
        _check_cancel()
        run_metadata["successful_models"] = list(detailed_results)
        run_metadata["n_models_requested"] = len(selected_models)
        run_metadata["n_models_completed"] = len(detailed_results)
        run_metadata["n_models_failed"] = len(run_metadata["failed_models"])
        return detailed_results, rows, equations_report

    def generate_shap_plot(self):
        if self._models_busy_guard():
            return
        if not self.detailed_results:
            messagebox.showwarning("Warning", "Please run models first!")
            return
        names = list(self.detailed_results.keys())
        dlg = tk.Toplevel(self.root)
        dlg.title("Generate SHAP Explanation")
        dlg.geometry("420x220")
        dlg.transient(self.root)
        dlg.grab_set()
        ttk.Label(dlg, text="Model:").pack(pady=8)
        var = tk.StringVar(value=names[0])
        ttk.Combobox(dlg, textvariable=var, values=names, state="readonly").pack()

        def start():
            name = var.get()
            res = self.detailed_results[name]
            model = res["trained_model"]
            use_kernel = False
            if (
                SHAP_AVAILABLE
                and not hasattr(model, "estimators_")
                and not hasattr(model, "coef_")
            ):
                use_kernel = messagebox.askyesno(
                    "SHAP method",
                    "Use KernelExplainer? It can be slow but now runs in the background.\nNo = use labelled importance/correlation fallback.",
                    parent=dlg,
                )
            dlg.destroy()
            q = queue.Queue()
            win = tk.Toplevel(self.root)
            win.title("SHAP computation running")
            win.geometry("460x120")
            win.transient(self.root)
            ttk.Label(
                win,
                text="Computing SHAP/importance data in background. The main window remains usable.",
                wraplength=430,
            ).pack(pady=20)
            ttk.Label(
                win, text="Closing this notice does not freeze model computation."
            ).pack()

            def worker():
                try:
                    Xuse, Xbackground, shap_provenance = _prepare_shap_data(res)
                    sv = None
                    approx = ""
                    kind = "fallback"
                    reason = ""
                    if SHAP_AVAILABLE:
                        try:
                            if hasattr(model, "estimators_"):
                                sv = shap.TreeExplainer(
                                    model,
                                    data=Xbackground,
                                    feature_perturbation="interventional",
                                )(Xuse)
                                kind = "shap"
                            elif hasattr(model, "coef_"):
                                sv = shap.LinearExplainer(model, Xbackground)(Xuse)
                                kind = "shap"
                                if "PLSR" in name or "PCR" in name:
                                    approx = " (approximate linear SHAP)"
                            elif use_kernel:
                                ex = shap.KernelExplainer(model.predict, Xbackground)
                                sv = ex.shap_values(Xuse)
                                kind = "shap"
                            else:
                                reason = (
                                    "No fast explainer; KernelExplainer not selected"
                                )
                        except Exception as exc:
                            reason = f"SHAP explainer failed: {exc}"
                    else:
                        reason = "SHAP package is not installed"
                    q.put(("done", (kind, sv, Xuse, approx, reason, shap_provenance)))
                except Exception as exc:
                    q.put(("error", str(exc)))

            threading.Thread(target=worker, daemon=True).start()

            def poll():
                try:
                    tag, payload = q.get_nowait()
                except queue.Empty:
                    root = self.root
                    if win.winfo_exists():
                        root.after(100, poll)
                    return
                try:
                    win.destroy()
                except Exception:
                    pass
                if tag == "error":
                    messagebox.showerror("SHAP Error", payload, parent=self.root)
                    return
                self._render_shap_result(name, payload, res)

            self.root.after(100, poll)

        ttk.Button(dlg, text="Compute in background", command=start).pack(pady=16)

    def _render_shap_result(self, m_name, payload, res=None):
        res = res or self.detailed_results[m_name]
        feature_names = list(res["feature_names"])
        if len(payload) == 5:
            kind, shap_values, X_use, approx_suffix, reason = payload
            shap_provenance = {}
        elif len(payload) == 6:
            (
                kind,
                shap_values,
                X_use,
                approx_suffix,
                reason,
                shap_provenance,
            ) = payload
        else:
            raise ValueError("SHAP payload must contain five or six items.")
        res["last_shap_provenance"] = shap_provenance
        win = tk.Toplevel(self.root)
        win.title(f"🧬 SHAP Analysis - {m_name}{approx_suffix}")
        win.geometry("860x640")
        win.minsize(680, 500)
        bottom = ttk.Frame(win, padding=5)
        if kind == "shap" and shap_values is not None:
            try:
                shap.summary_plot(
                    shap_values, X_use, feature_names=feature_names, show=False
                )
                fig = plt.gcf()
                try:
                    fig.tight_layout()
                except Exception:
                    pass
            except Exception as exc:
                kind = "fallback"
                reason = f"SHAP plotting failed: {exc}"
        if kind != "shap" or shap_values is None:
            fig = Figure(figsize=(8, 6), dpi=100)
            ax = fig.add_subplot(111)
            vals = np.asarray(
                res.get("importance_values", res["coefficients"]), dtype=float
            ).ravel()
            idx = np.argsort(np.abs(vals))[-min(15, len(vals)) :]
            vals = vals[idx]
            labels = [str(feature_names[i]) for i in idx]
            ax.barh(labels, vals, color="teal")
            ax.set_xlabel("Standardized coefficient / importance / labelled proxy")
            ax.set_title(f"Importance fallback for {m_name}\n{reason}", wrap=True)
            fig.tight_layout()
        canvas = FigureCanvasTkAgg(fig, master=win)
        canvas.draw()
        canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True, padx=10, pady=5)
        bottom.pack(fill=tk.X, padx=10, pady=5)
        toolbar = NavigationToolbar2Tk(canvas, bottom)
        toolbar.update()
        toolbar.pack(side=tk.LEFT)

        def save_fig():
            fp = filedialog.asksaveasfilename(
                defaultextension=".png",
                filetypes=[("PNG", "*.png"), ("PDF", "*.pdf"), ("SVG", "*.svg")],
                parent=win,
            )
            if fp:
                fig.savefig(fp, dpi=300, bbox_inches="tight")
                messagebox.showinfo("Success", f"Saved to:\n{fp}", parent=win)

        def save_data():
            fp = filedialog.asksaveasfilename(
                defaultextension=".xlsx", filetypes=[("Excel", "*.xlsx")], parent=win
            )
            if not fp:
                return
            if shap_values is not None and kind == "shap":
                try:
                    values = _shap_value_array(shap_values)
                    mean_abs = np.mean(np.abs(values), axis=0)
                    df = pd.DataFrame(
                        {
                            "Feature": feature_names[: len(mean_abs)],
                            "Mean_Abs_SHAP": mean_abs,
                        }
                    ).sort_values("Mean_Abs_SHAP", ascending=False)
                except Exception:
                    df = pd.DataFrame(
                        {"Feature": feature_names, "Note": "See plotted SHAP values"}
                    )
            else:
                vals = np.asarray(
                    res.get("importance_values", res["coefficients"])
                ).ravel()
                df = pd.DataFrame(
                    {
                        "Feature": feature_names,
                        "Importance_value": vals,
                        "Abs_value": np.abs(vals),
                        "Reason": reason,
                    }
                )
            provenance_rows = [
                {
                    "Item": key,
                    "Value": json.dumps(value, ensure_ascii=False)
                    if isinstance(value, (dict, list))
                    else value,
                }
                for key, value in shap_provenance.items()
            ]
            with pd.ExcelWriter(fp, engine="openpyxl") as writer:
                _write_excel_table(df, writer, "SHAP_Summary")
                _write_excel_table(
                    pd.DataFrame(
                        provenance_rows or [{"Item": "Provenance", "Value": "Not recorded for legacy payload"}]
                    ),
                    writer,
                    "SHAP_Provenance",
                )
                if kind == "shap" and shap_values is not None:
                    values = _shap_value_array(shap_values)
                    source_rows = shap_provenance.get(
                        "explained_original_source_rows_zero_based", []
                    )
                    if values.ndim == 2 and len(source_rows) == values.shape[0]:
                        value_df = pd.DataFrame(
                            values,
                            columns=[f"SHAP_{f}" for f in feature_names[: values.shape[1]]],
                        )
                        value_df.insert(
                            0, "Original_Source_Row_Zero_Based", source_rows
                        )
                        _write_excel_table(
                            value_df, writer, "SHAP_Values_By_Source_Row"
                        )
            overflow_path = _save_excel_overflow_sidecar(writer, fp)
            messagebox.showinfo(
                "Success", f"Saved to:\n{fp}\nLossless overflow companion:\n{overflow_path}", parent=win
            )

        ttk.Button(bottom, text="💾 Save Figure", command=save_fig).pack(
            side=tk.RIGHT, padx=4
        )
        ttk.Button(bottom, text="📊 Save Data", command=save_data).pack(
            side=tk.RIGHT, padx=4
        )

    @guard_models_busy
    def open_plotter(self):
        if not self.detailed_results:
            messagebox.showwarning("Warning", "Please run models first!")
            return
        PlotViewerWindow(self.root, self.detailed_results)

    def _export_pairwise_sheet(self, writer, df_comp):
        """Export every planned pair with valid/skipped/undefined accounting."""
        try:
            names = list(df_comp["Model"])
            n_planned = len(names) * (len(names) - 1) // 2
            if not _pairwise_design_valid(self.detailed_results, names) and names:
                note = "Pairwise Wilcoxon tests were SKIPPED. With Random Split Repeats > 1, each model's stored predictions can come from a different representative repeat. Pairing absolute errors across different test sets is invalid. Re-run with Repeats = 1 or use a separate external test set."
                records = [_undefined_pair_record(a, b, "skipped_invalid_paired_repeats", note, "No valid pairwise inference was produced; pairing across different representative repeats is invalid.", note) for i, a in enumerate(names) for b in names[i + 1:]]
                for rec in records:
                    rec.update(N_Pairs_Planned=n_planned, N_Tests_Valid=0, N_Tests_Excluded=n_planned, Multiplicity_Family=f"No valid completed tests among {n_planned} planned model pairs; multiplicity adjustment was not performed.")
                n_valid = 0
            else:
                records = _evaluate_pair_records(self.detailed_results, names, self._log)
                n_planned, n_valid = _apply_pairwise_multiplicity(records)
            if not records:
                records = [{"Status": "no_model_pairs", "N_Pairs_Planned": 0, "N_Tests_Valid": 0, "N_Tests_Excluded": 0, "Note": "At least two models are required for pairwise comparison."}]
                n_valid = 0
            _write_excel_table(pd.DataFrame(records), writer, "Model_Pairwise_Tests")
            self._log(f"Pairwise Wilcoxon accounting: planned={n_planned}; valid={n_valid}; excluded={n_planned - n_valid}; every planned pair exported.")
        except Exception as exc:
            import traceback
            self._log("Pairwise export exception traceback:\n" + traceback.format_exc())
            _write_excel_table(pd.DataFrame({"Note": ["Pairwise Wilcoxon tests failed and were not completed. See session log for traceback."], "Error": [str(exc)]}), writer, "Model_Pairwise_Tests")


    @guard_models_busy
    def export_excel(self):
        metadata = _run_metadata_for_export(self)
        if not self.detailed_results and not metadata.get("model_execution_status"):
            messagebox.showwarning("Warning", "Please run models first!")
            return
        try:
            n_boot = int(self.n_boot_var.get())
            if not 100 <= n_boot <= 10000:
                raise ValueError
        except ValueError:
            messagebox.showwarning("CI bootstrap count", "CI boot must be an integer between 100 and 10000.")
            return
        file_path = filedialog.asksaveasfilename(defaultextension=".xlsx", filetypes=[("Excel Workbook", "*.xlsx")])
        if not file_path:
            return
        try:
            with pd.ExcelWriter(file_path, engine="openpyxl") as writer:
                if self.detailed_results:
                    _export_successful_model_tables(self, writer, n_boot)
                    _export_prediction_provenance_tables(self, writer)
                    _export_selection_comparison_tables(self, writer)
                _write_excel_table(pd.DataFrame(build_manifest_rows(metadata)), writer, "Run_Manifest")
                status_rows = build_model_execution_status_rows(metadata)
                if status_rows:
                    _write_excel_table(pd.DataFrame(status_rows), writer, "Model_Execution_Status")
                if not self.detailed_results:
                    _write_excel_table(pd.DataFrame({"Status": ["all_requested_models_failed"], "Note": ["No predictive result was fabricated. Inspect Model_Execution_Status and Run_Manifest."]}), writer, "Run_Outcome")
            sidecar_path = _export_report_sidecar(self, file_path, writer, metadata)
            messagebox.showinfo("Success", f"Full report exported successfully to:\n{file_path}\n\nLossless provenance sidecar:\n{sidecar_path}")
            self._log(f"Excel report exported to {os.path.basename(file_path)}; provenance sidecar exported to {sidecar_path.name}")
        except Exception as exc:
            import traceback
            self._log("Export exception traceback:\n" + traceback.format_exc())
            messagebox.showerror("Export Error", str(exc))

    def show_about(self):
        """Display the same versioned program information used by documentation."""
        messagebox.showinfo(
            "About Regression Analyzer Pro",
            "\n".join(get_about_lines()),
            parent=self.root,
        )

    @guard_models_busy
    def open_data_overview(self):
        if self.setup_data is None:
            messagebox.showwarning("Warning", "Please load data first!")
            return
        df_X = self.setup_data["df_X_cal"]
        X = df_X.apply(pd.to_numeric, errors="coerce").values.astype(float)
        shown = min(X.shape[1], 40)
        X = X[:, :shown]
        win = tk.Toplevel(self.root)
        win.title("Data Overview — distributions and correlation structure")
        win.geometry("1060x520")
        win.minsize(760, 420)
        fig = Figure(figsize=(10, 4.5), dpi=100)
        ax1 = fig.add_subplot(121)
        ax2 = fig.add_subplot(122)
        sd = np.nanstd(X, axis=0)
        sd[sd == 0] = 1.0
        z = (X - np.nanmean(X, axis=0)) / sd
        ax1.boxplot(
            [z[:, j] for j in range(shown)],
            tick_labels=[str(i) for i in range(shown)],
            showfliers=False,
        )
        ax1.axhline(0, color="r", linestyle=":", alpha=0.6)
        ax1.set_title("Feature distributions (display-standardized)")
        ax1.set_xlabel("Feature index")
        ax1.set_ylabel("z units (display only)")
        corr = np.corrcoef(X, rowvar=False) if shown > 1 else np.ones((1, 1))
        corr = np.atleast_2d(corr)
        im = ax2.imshow(corr, cmap="RdBu_r", vmin=-1, vmax=1, interpolation="nearest")
        ax2.set_title("Pearson correlation structure")
        ax2.set_xlabel("Feature index")
        ax2.set_ylabel("Feature index")
        fig.colorbar(im, ax=ax2, label="Pearson r")
        fig.tight_layout()
        canvas = FigureCanvasTkAgg(fig, master=win)
        canvas.draw()
        canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        bottom = ttk.Frame(win)
        bottom.pack(fill=tk.X)
        toolbar = NavigationToolbar2Tk(canvas, bottom)
        toolbar.update()
        toolbar.pack(side=tk.LEFT)

        def save_overview():
            fp = filedialog.asksaveasfilename(
                defaultextension=".png",
                filetypes=[("PNG", "*.png"), ("PDF", "*.pdf")],
                parent=win,
            )
            if fp:
                fig.savefig(fp, dpi=300, bbox_inches="tight")

        ttk.Button(bottom, text="Save High-Res Figure", command=save_overview).pack(
            side=tk.RIGHT, padx=5
        )

    def _show_t2_diagnostics(self, win, m, res):
        y_true = res["y_test"]
        y_pred = res["y_hat_ext"]
        try:
            Xte = res.get("Xte")
            if Xte is None:
                messagebox.showinfo(
                    "Info", "Distance diagnostics require stored Xte.", parent=win
                )
                return
            (
                _,
                diagnostic_summary,
                _,
                lev_d,
                t2,
                diagnostic_status,
            ) = detect_outliers_residual_leverage(
                y_true,
                y_pred,
                Xte,
                X_reference=res.get("Xtr"),
                return_status=True,
                groups=res.get("test_groups"),
            )
            if diagnostic_status.get("status") != "complete":
                messagebox.showinfo("Diagnostics unavailable", diagnostic_summary, parent=win)
                return
            lev_d = np.asarray(lev_d, dtype=float)
            t2 = np.asarray(t2, dtype=float)
            if (
                not len(t2)
                or not np.all(np.isfinite(t2))
                or not np.all(np.isfinite(lev_d))
            ):
                messagebox.showinfo(
                    "Diagnostics unavailable",
                    "Distance diagnostics did not produce finite values.",
                    parent=win,
                )
                return
            t2_win = tk.Toplevel(win)
            t2_win.title(f"Squared Mahalanobis / Feature-Space Distance - {m}")
            t2_win.geometry("780x440")
            t2_win.minsize(600, 340)
            t2_win.resizable(True, True)
            fig2 = Figure(figsize=(7, 3.5), dpi=100)
            ax1 = fig2.add_subplot(121)
            ax2 = fig2.add_subplot(122)
            ax1.scatter(range(len(t2)), t2, edgecolors="k", alpha=0.7)
            p_dim = Xte.shape[1]
            n_ref = len(res.get("Xtr", []))
            if (
                diagnostic_status.get("f_limit_applicable")
                and diagnostic_status.get("limit_basis")
                == "classical_new_observation_F_limit"
            ):
                t2_crit = mahalanobis_observation_limit(n_ref, p_dim)
                if np.isfinite(t2_crit):
                    ax1.axhline(
                        t2_crit,
                        color="r",
                        linestyle="--",
                        label="New-observation F limit (0.95)",
                    )
            ax1.axhline(
                np.percentile(t2, 95),
                color="orange",
                linestyle=":",
                label="Empirical 95th percentile",
            )
            ax1.set_title("Squared Mahalanobis distance (training reference)")
            ax1.set_xlabel("Sample index")
            ax1.set_ylabel("Squared Mahalanobis distance")
            ax1.legend(fontsize=8)
            ax2.scatter(
                range(len(lev_d)), lev_d, edgecolors="k", alpha=0.7, color="orange"
            )
            ax2.axhline(
                np.percentile(lev_d, 95),
                color="r",
                linestyle="--",
                label="95th percentile",
            )
            ax2.set_title("Mahalanobis distance (feature space)")
            ax2.set_xlabel("Sample index")
            ax2.set_ylabel("Distance")
            ax2.legend(fontsize=8)
            fig2.tight_layout()
            c2 = FigureCanvasTkAgg(fig2, master=t2_win)
            c2.draw()
            tbar2 = NavigationToolbar2Tk(c2, t2_win)
            tbar2.update()
            tbar2.pack(side=tk.TOP, fill=tk.X)
            c2.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        except Exception as e:
            messagebox.showerror("Error", str(e), parent=win)

    def _show_residual_contrib_map(self, win, m, res):
        y_true = res["y_test"]
        y_pred = res["y_hat_ext"]
        resid = y_true - y_pred
        try:
            Xte = res.get("Xte")
            if Xte is None or Xte.shape[1] < 2:
                messagebox.showinfo(
                    "Info",
                    "Contribution plot requires stored feature matrix.",
                    parent=win,
                )
                return
            # Full contribution matrix
            contrib_full = resid[:, None] * Xte
            n_samp, n_feat = contrib_full.shape
            # Downsample features if very wide for display
            if n_feat > 200:
                step = max(1, n_feat // 200)
                feat_idx = np.arange(0, n_feat, step)
                mat = contrib_full[:, feat_idx]
                title_extra = f" (features downsampled every {step})"
            else:
                mat = contrib_full
                title_extra = " (all features)"
            # Limit samples for display if huge
            if n_samp > 100:
                samp_idx = np.argsort(np.abs(resid))[-100:]
                mat = mat[samp_idx]
                title_extra += " | top 100 |residual| samples"
            contrib_win = tk.Toplevel(win)
            contrib_win.title(f"Residual × Feature Cross-Product Heatmap - {m}")
            contrib_win.geometry("900x500")
            contrib_win.minsize(700, 400)
            contrib_win.resizable(True, True)
            figc = Figure(figsize=(9, 4.5), dpi=100)
            axc = figc.add_subplot(111)
            vmax = np.percentile(np.abs(mat), 98) if mat.size else 1.0
            im = axc.imshow(
                mat,
                aspect="auto",
                cmap="RdBu_r",
                vmin=-vmax,
                vmax=vmax,
                interpolation="nearest",
            )
            axc.set_title(
                f"Residual × feature cross-product (diagnostic, not prediction contribution){title_extra}"
            )
            axc.set_xlabel("Feature index")
            axc.set_ylabel("Sample index")
            figc.colorbar(im, ax=axc, label="Residual × feature value")
            figc.tight_layout()
            cc = FigureCanvasTkAgg(figc, master=contrib_win)
            cc.draw()
            cc.get_tk_widget().pack(fill=tk.BOTH, expand=True)
            bottom_c = ttk.Frame(contrib_win)
            bottom_c.pack(fill=tk.X)
            tbar_c = NavigationToolbar2Tk(cc, bottom_c)
            tbar_c.update()
            tbar_c.pack(side=tk.LEFT)

            def save_contrib():
                fp = filedialog.asksaveasfilename(
                    defaultextension=".png",
                    filetypes=[
                        ("PNG Image", "*.png"),
                        ("PDF Document", "*.pdf"),
                        ("SVG Vector", "*.svg"),
                    ],
                    title="Save Contribution Map",
                    parent=contrib_win,
                )
                if fp:
                    try:
                        figc.savefig(fp, dpi=300, bbox_inches="tight")
                        messagebox.showinfo(
                            "Success",
                            f"Contribution map saved to:\n{fp}",
                            parent=contrib_win,
                        )
                    except Exception as e:
                        messagebox.showerror("Error", str(e), parent=contrib_win)

            ttk.Button(
                bottom_c, text="💾 Save High-Res Figure", command=save_contrib
            ).pack(side=tk.RIGHT, padx=5)
        except Exception as e:
            messagebox.showerror("Error", str(e), parent=win)

    @guard_models_busy
    def open_residual_plot(self):
        if not self.detailed_results:
            messagebox.showwarning("Warning", "Please run models first!")
            return
        # Simple residual vs predicted for the selected prespecified representative repeat
        names = list(self.detailed_results.keys())
        dialog = tk.Toplevel(self.root)
        dialog.title("Residual Plot")
        dialog.geometry("350x150")
        ttk.Label(dialog, text="Select model:").pack(pady=5)
        sel = tk.StringVar(value=names[0])
        cb = ttk.Combobox(dialog, textvariable=sel, values=names, state="readonly")
        cb.pack(pady=5)

        def show():
            m = sel.get()
            dialog.destroy()
            res = self.detailed_results[m]
            y_true = res["y_test"]
            y_pred = res["y_hat_ext"]
            resid = y_true - y_pred
            # Flag outliers only to the extent supported by explicit diagnostic status.
            diagnostic_state = "diagnostics not requested"
            try:
                Xte = res.get("Xte")
                if Xte is not None and len(Xte) == len(y_true):
                    (
                        out_mask,
                        _,
                        _,
                        _,
                        _,
                        diagnostic_status,
                    ) = detect_outliers_residual_leverage(
                        y_true,
                        y_pred,
                        Xte,
                        X_reference=res.get("Xtr"),
                        return_status=True,
                        groups=res.get("test_groups"),
                    )
                    diagnostic_state = diagnostic_status.get("status", "unknown")
                else:
                    out_mask = np.zeros(len(y_true), dtype=bool)
                    diagnostic_state = "feature_matrix_unavailable"
            except (
                ValueError,
                TypeError,
                IndexError,
                ZeroDivisionError,
                np.linalg.LinAlgError,
                FloatingPointError,
            ) as diagnostic_error:
                out_mask = np.zeros(len(y_true), dtype=bool)
                diagnostic_state = f"diagnostics failed: {diagnostic_error}"

            win = tk.Toplevel(self.root)
            win.title(f"Residuals - {m}")
            win.geometry("720x500")
            win.minsize(560, 400)
            win.resizable(True, True)
            fig = Figure(figsize=(6, 4), dpi=100)
            ax = fig.add_subplot(111)
            normal = ~out_mask
            ax.scatter(
                y_pred[normal],
                resid[normal],
                edgecolors="k",
                alpha=0.7,
                label="Other observations",
            )
            if np.any(out_mask):
                ax.scatter(
                    y_pred[out_mask],
                    resid[out_mask],
                    color="red",
                    edgecolors="k",
                    s=60,
                    label="Potential outlier",
                )
            ax.axhline(0, color="r", linestyle="--")
            ax.set_xlabel("Predicted")
            ax.set_ylabel("Residual (Actual - Predicted)")
            ax.set_title(f"Residuals vs Predicted ({m})\nDiagnostic state: {diagnostic_state}", fontsize=10)
            ax.legend()
            ax.grid(True, alpha=0.3)
            fig.tight_layout()
            canvas = FigureCanvasTkAgg(fig, master=win)
            canvas.draw()
            canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)

            bottom = ttk.Frame(win)
            bottom.pack(fill=tk.X)
            toolbar = NavigationToolbar2Tk(canvas, bottom)
            toolbar.update()
            toolbar.pack(side=tk.LEFT)

            def save_resid():
                fp = filedialog.asksaveasfilename(
                    defaultextension=".png",
                    filetypes=[
                        ("PNG Image", "*.png"),
                        ("PDF Document", "*.pdf"),
                        ("SVG Vector", "*.svg"),
                    ],
                    title="Save Residual Plot",
                    parent=win,
                )
                if fp:
                    try:
                        fig.savefig(fp, dpi=300, bbox_inches="tight")
                        messagebox.showinfo(
                            "Success", f"Residual plot saved to:\n{fp}", parent=win
                        )
                    except Exception as e:
                        messagebox.showerror("Error", str(e), parent=win)

            # Also offer squared-distance / feature-space contribution view
            def show_t2():
                self._show_t2_diagnostics(win, m, res)

            # Full residual contribution map (all samples × all features, downsampled if large)
            def show_contrib():
                self._show_residual_contrib_map(win, m, res)

            ttk.Button(bottom, text="💾 Save High-Res Figure", command=save_resid).pack(
                side=tk.RIGHT, padx=5
            )
            ttk.Button(bottom, text="📐 Distance Diagnostics", command=show_t2).pack(
                side=tk.RIGHT, padx=5
            )
            ttk.Button(bottom, text="📈 Contribution Plot", command=show_contrib).pack(
                side=tk.RIGHT, padx=5
            )

        ttk.Button(dialog, text="Show Residuals", command=show).pack(pady=10)

    def run_y_scramble(self):
        if self._run_in_progress:
            self._models_busy_guard()
            return
        if not self.detailed_results or not self.setup_data:
            messagebox.showwarning("Warning", "Please run models first!")
            return
        names = list(self.detailed_results.keys())
        dlg = tk.Toplevel(self.root)
        dlg.title("Y-Scramble Test")
        dlg.geometry("620x440")
        dlg.transient(self.root)
        dlg.grab_set()
        ttk.Label(dlg, text="Model:").pack(anchor="w", padx=12, pady=(10, 0))
        model_var = tk.StringVar(value=names[0])
        ttk.Combobox(dlg, textvariable=model_var, values=names, state="readonly").pack(
            fill=tk.X, padx=12
        )
        ttk.Label(dlg, text="Test type:").pack(anchor="w", padx=12, pady=(8, 0))
        mode_var = tk.StringVar(value="Full pipeline (nested Q²)")
        ttk.Combobox(
            dlg,
            textvariable=mode_var,
            values=[
                "Full pipeline (nested Q²)",
                "Fixed specification (fast conditional)",
            ],
            state="readonly",
        ).pack(fill=tk.X, padx=12)
        ttk.Label(dlg, text="Permutation design:").pack(
            anchor="w", padx=12, pady=(8, 0)
        )
        permutation_var = tk.StringVar(
            value="Auto (within-group restriction when groups are active)"
        )
        ttk.Combobox(
            dlg,
            textvariable=permutation_var,
            values=[
                "Auto (within-group restriction when groups are active)",
                "Within-group restricted rows",
                "Whole-group response vectors (equal group sizes)",
                "Unrestricted rows (requires exchangeability)",
            ],
            state="readonly",
        ).pack(fill=tk.X, padx=12)
        ttk.Label(
            dlg, text="Permutations (default 199; minimum p resolution = 1/(valid+1)):"
        ).pack(anchor="w", padx=12, pady=(8, 0))
        n_var = tk.StringVar(value="199")
        ttk.Entry(dlg, textvariable=n_var, width=10).pack(anchor="w", padx=12)
        ttk.Label(
            dlg,
            text=(
                "Runs in background. Full-pipeline mode (recommended default) repeats "
                "feature selection and tuning. Fixed-specification mode freezes the "
                "observed-y representative features/hyperparameters and is conditional, "
                "not full adaptive-pipeline inference. Failed fits are reported, never R²=0."
            ),
            wraplength=530,
            justify="left",
        ).pack(padx=12, pady=8)

        def start():
            try:
                nperm = int(n_var.get())
                if nperm < 1:
                    raise ValueError
            except ValueError:
                messagebox.showwarning(
                    "Invalid value",
                    "Permutations must be a whole number >= 1.",
                    parent=dlg,
                )
                return
            resolution_warning = permutation_resolution_warning(nperm)
            if resolution_warning and not messagebox.askyesno(
                "Limited permutation resolution",
                resolution_warning + "\n\nRun anyway and report the limitation?",
                parent=dlg,
            ):
                return
            m_name = model_var.get()
            mode = mode_var.get()
            permutation_text = permutation_var.get()
            permutation_design = (
                "auto"
                if permutation_text.startswith("Auto")
                else (
                    "within_groups"
                    if permutation_text.startswith("Within-group")
                    else (
                        "whole_groups"
                        if permutation_text.startswith("Whole-group")
                        else "unrestricted"
                    )
                )
            )
            dlg.destroy()
            self._start_scramble(m_name, mode, nperm, permutation_design)

        ttk.Button(dlg, text="Run Y-scramble in background", command=start).pack(pady=6)

    def _start_scramble(self, m_name, mode, nperm, permutation_design="auto"):
        self._run_in_progress = True
        self._cancel_event = threading.Event()
        self._run_start_time = time.perf_counter()
        self._last_scramble_report = None
        self.scramble_report_btn.config(state=tk.DISABLED)
        self._scramble_queue = queue.Queue()
        self.load_button.config(state=tk.DISABLED)
        self.run_button.config(state=tk.DISABLED)
        self.cancel_run_btn.config(state=tk.NORMAL)
        self.progress_bar.config(value=0, maximum=100)
        self.progress_label_var.set("Starting Y-scramble in background…")
        threading.Thread(
            target=self._scramble_worker,
            args=(
                m_name,
                mode,
                nperm,
                self.detailed_results[m_name],
                self._cancel_event,
                permutation_design,
            ),
            daemon=True,
            name="YScrambleWorker",
        ).start()
        self.root.after(100, self._poll_scramble_queue)

    def _scramble_worker(
        self,
        m_name,
        mode,
        nperm,
        res,
        cancel_event,
        permutation_design="auto",
    ):
        global _ACTIVE_CANCEL_EVENT, _STAGE_HOOK
        _ACTIVE_CANCEL_EVENT = cancel_event
        _STAGE_HOOK = lambda msg: self._scramble_queue.put(("stage", msg))
        try:
            ui = res["ui_snapshot"]
            folds = 3 if ui["is_fast"] else 5
            y_train = res["y_train"]
            seed_q = 777
            groups = res.get("train_groups")
            procedure_scope = build_scramble_scope_metadata(m_name, mode, res, folds)

            real_stat = _scramble_statistic(
                m_name, mode, res, folds, seed_q, groups, y_train
            )
            if not np.isfinite(real_stat):
                raise RuntimeError(
                    "Real permutation-test statistic is undefined (NaN/inf); test aborted."
                )
            values, failures, applied_permutation_design = _collect_scramble_null(
                m_name, mode, nperm, res, folds, seed_q, groups,
                permutation_design,
                lambda done, total: self._scramble_queue.put(
                    ("progress", (done, total, f"Y-scramble permutations: {done}/{total}"))
                ),
            )
            vals = np.asarray(values, dtype=float)
            if len(vals) == 0:
                raise RuntimeError(
                    "All permutations failed: "
                    + (failures[0] if failures else "unknown error")
                )
            n_ge = int(np.sum(vals >= real_stat))
            p = (n_ge + 1) / (len(vals) + 1)
            failure_rate = len(failures) / max(1, nperm)
            p_type = (
                "Monte Carlo permutation p with +1 correction (all requested permutations valid)"
                if not failures
                else "conditional Monte Carlo p on completed permutations (not exact under differential failures)"
            )
            resolution_warning = permutation_resolution_warning(len(vals))
            note = (
                f"WARNING: {100*failure_rate:.1f}% of permutations failed. Inspect model stability."
                if failure_rate > 0.2
                else (
                    f"Failed permutations excluded ({len(failures)})."
                    if failures
                    else "All permutations completed."
                )
            )
            scope_display = (
                "CONDITIONAL SCOPE: features and hyperparameters are frozen from the "
                "observed-y representative fit; adaptive selection/tuning is NOT repeated."
                if procedure_scope["procedure"] == "fixed_specification_conditional"
                else "FULL-PIPELINE SCOPE: feature selection, Stepwise, preprocessing, "
                "scaling and tuning are repeated inside the nested procedure."
            )
            summary = (
                f"Y-Scramble — {m_name}\nTest: {mode}\n{scope_display}\n"
                f"Permutation design: {applied_permutation_design}\nReal statistic (R²): {real_stat:.4f}\n"
                f"Requested: {nperm}; valid: {len(vals)}; failed/excluded: {len(failures)}\n"
                f"Null R² mean ± SD: {np.mean(vals):.4f} ± {np.std(vals):.4f}; max: {np.max(vals):.4f}\n"
                f"Null >= real: {n_ge}/{len(vals)} | p = {p:.4f}\nInterpretation: {p_type}\n"
                f"Minimum p resolution: {1/(len(vals)+1):.4f}\n{note}"
                + (f"\nRESOLUTION WARNING: {resolution_warning}" if resolution_warning else "")
                + (f"\nFirst failure diagnostic: {failures[0]}" if failures else "")
            )
            report_data = {
                "model": m_name,
                "mode": mode,
                "procedure_scope": procedure_scope,
                "permutation_design": applied_permutation_design,
                "permutation_exchangeability_note": (
                    "Within-group row exchangeability; tests within-group association, not a pure between-group null."
                    if applied_permutation_design == "within_group_restricted"
                    else (
                        "Whole-group response-vector exchangeability; requires equal group sizes and exchangeable clusters."
                        if applied_permutation_design == "whole_group_response_vectors"
                        else "Unrestricted row exchangeability; not appropriate for dependent clustered rows."
                    )
                ),
                "real_statistic": float(real_stat),
                "permutations_requested": int(nperm),
                "valid_permutations": int(len(vals)),
                "failed_permutations": int(len(failures)),
                "null_mean": float(np.mean(vals)),
                "null_sd": float(np.std(vals)),
                "null_max": float(np.max(vals)),
                "n_ge": n_ge,
                "p_value": float(p),
                "p_value_type": p_type,
                "minimum_p_resolution": float(1 / (len(vals) + 1)),
                "resolution_warning": resolution_warning,
                "alpha_resolution_check": 0.05,
                "seeds": {"Q2_seed": seed_q, "null_seeds": "10000 + i"},
                "null_values": [float(v) for v in vals],
                "failure_reasons": failures,
                "display_summary": summary,
                "ui_snapshot": res.get("ui_snapshot", {}),
                "hyperparameters": {
                    "alpha": res.get("chosen_alpha"),
                    "n_components": res.get("chosen_n_components"),
                    "actual_fitted_n_components": res.get("actual_fitted_n_components"),
                    "tree": res.get("chosen_tree"),
                },
                "selected_features": [str(f) for f in res.get("feature_names", [])],
                "run_id": res.get("run_metadata", {}).get("run_id"),
                "data_sha256": res.get("run_metadata", {}).get("data_sha256"),
                "data_sha256_prefix": res.get("run_metadata", {}).get(
                    "data_sha256_prefix",
                    str(res.get("run_metadata", {}).get("data_sha256", ""))[:16],
                ),
                "n_repeats": res.get("n_repeats", 1),
                "group_aware_validation": bool(
                    res.get("run_metadata", {}).get("group_aware_validation")
                ),
                "representative_note": "Prespecified first-completed-repeat feature/model specification; no external-best selection",
            }
            self._scramble_queue.put(("done", (summary, report_data)))
        except _RunCancelled:
            self._scramble_queue.put(
                ("cancelled", "Y-scramble cancelled. Model results were unchanged.")
            )
        except Exception as exc:
            import traceback

            self._scramble_queue.put(
                ("error", f"{exc}\n{traceback.format_exc()[-1500:]}")
            )
        finally:
            _STAGE_HOOK = None
            _ACTIVE_CANCEL_EVENT = None
            _set_stage_context("")

    def _poll_scramble_queue(self):
        if not self._run_in_progress:
            return
        terminal = False
        try:
            while True:
                kind, payload = self._scramble_queue.get_nowait()
                if kind == "progress":
                    done, total, msg = payload
                    self.progress_bar.config(value=100 * done / max(1, total))
                    self.progress_label_var.set(msg)
                elif kind == "stage":
                    self.progress_label_var.set(payload)
                elif kind in ("done", "cancelled", "error"):
                    self._reset_model_run_controls()
                    self.elapsed_var.set(
                        f"Elapsed: {time.perf_counter()-self._run_start_time:.1f} s"
                    )
                    display_payload = payload
                    if kind == "done" and isinstance(payload, tuple):
                        display_payload, self._last_scramble_report = payload
                        self.scramble_report_btn.config(state=tk.NORMAL)
                    self.progress_label_var.set(
                        "Y-scramble finished."
                        if kind == "done"
                        else str(display_payload)
                    )
                    if kind == "done":
                        self.progress_bar.config(value=100)
                        self.status_var.set("Y-scramble finished.")
                        self._log(str(display_payload))
                        messagebox.showinfo(
                            "Y-Scramble", str(display_payload), parent=self.root
                        )
                    elif kind == "cancelled":
                        self.status_var.set("Y-scramble cancelled.")
                    else:
                        self.status_var.set("Y-scramble error.")
                        messagebox.showerror(
                            "Y-Scramble Error", str(display_payload), parent=self.root
                        )
                    terminal = True
                    break
        except queue.Empty:
            pass
        if not terminal:
            self.root.after(100, self._poll_scramble_queue)

    def save_scramble_report(self):
        if not self._last_scramble_report:
            messagebox.showinfo(
                "Scramble report",
                "Run a Y-scramble first; its report will then be available.",
            )
            return
        path = filedialog.asksaveasfilename(
            defaultextension=".json",
            filetypes=[("JSON", "*.json")],
            title="Save reproducible scramble report",
        )
        if path:
            try:
                with open(path, "w", encoding="utf-8") as f:
                    json.dump(
                        self._last_scramble_report, f, indent=2, ensure_ascii=False
                    )
                self._log(f"Scramble JSON report saved to {os.path.basename(path)}")
                messagebox.showinfo("Success", f"Scramble report saved to:\n{path}")
            except (OSError, TypeError, ValueError) as exc:
                messagebox.showerror("Error", str(exc))

    def _distribution_name(self):
        return "modular" if __name__ == "rap_gui" else "standalone"

    @guard_models_busy
    def save_model(self):
        if not self.detailed_results:
            messagebox.showwarning("Warning", "Please run models first!")
            return
        names = list(self.detailed_results.keys())
        dialog = tk.Toplevel(self.root)
        dialog.title("Save Model")
        dialog.geometry("350x120")
        ttk.Label(dialog, text="Select model to save:").pack(pady=5)
        sel = tk.StringVar(value=names[0])
        ttk.Combobox(dialog, textvariable=sel, values=names, state="readonly").pack(
            pady=5
        )

        def do_save():
            m = sel.get()
            dialog.destroy()
            res = self.detailed_results[m]
            path = filedialog.asksaveasfilename(
                defaultextension=".joblib", filetypes=[("Joblib", "*.joblib")]
            )
            if not path:
                return
            try:
                import joblib

                try:
                    application_sha256 = current_application_sha256()
                except (OSError, TypeError):
                    application_sha256 = None
                # The ClosedPipeline OBJECT is intentionally NOT pickled: a custom
                # class pickles by qualified name, so the file would fail to load
                # outside this app and even block the plain-data fallback. Instead
                # we store plain reconstruction args and rebuild the pipeline at
                # load time, requiring the matching format version and saving distribution for class-module compatibility.
                payload = {
                    # Duplicate model/scaler entries below are intentional for legacy fallback loading.
                    "pipeline_args": {
                        "model": res["trained_model"],
                        "scaler": res.get("scaler"),
                        "feature_names": list(res["feature_names"]),
                        "preprocessing": res["preprocessing"],
                        "mean_centering_mean": res.get("mean_centering_mean"),
                    },
                    "model": res["trained_model"],
                    "scaler": res.get("scaler"),
                    "feature_names": list(res["feature_names"]),
                    "preprocessing": res["preprocessing"],
                    "chosen_alpha": res.get("chosen_alpha"),
                    "chosen_n_components": res.get("chosen_n_components"),
                    "actual_fitted_n_components": res.get("actual_fitted_n_components"),
                    "calibration_domain": res.get("calibration_domain"),
                    "mean_centering_mean": res.get("mean_centering_mean"),
                    "intercept": res.get("intercept"),
                    "coefficients": res.get("coefficients"),
                    "vip_scores": res.get("vip_scores"),
                    "n_repeats": res.get("n_repeats", 1),
                    "application_version": APP_VERSION,
                    "application_sha256": application_sha256,
                    "run_metadata": res.get("run_metadata", {}),
                    "training_provenance": {
                        "feature_selection_status": res.get("feature_selection_status"),
                        "feature_selection_reason": res.get("feature_selection_reason"),
                        "importance_basis": res.get("importance_basis"),
                        "inference_status": res.get("inference_status"),
                        "adjusted_r2_model_df": res.get("adjusted_r2_model_df"),
                        "adjusted_r2_residual_df": res.get("adjusted_r2_residual_df"),
                        "adjusted_r2_proxy_type": res.get("adjusted_r2_proxy_type"),
                        "adjusted_r2_coefficient_floor": res.get("adjusted_r2_coefficient_floor"),
                        "representative_repeat_index_zero_based": res.get("representative_repeat_index_zero_based"),
                        "representative_repeat_seed": res.get("representative_repeat_seed"),
                        "representative_split_sha256": res.get("representative_split_sha256"),
                        "repeat_provenance": res.get("repeat_provenance", []),
                        "selection_stability_summary": build_selection_stability_summary(res),
                        "actual_outer_folds_by_repeat": res.get("actual_outer_folds_by_repeat", []),
                        "deployment_tuning_provenance": res.get("deployment_tuning_provenance", {}),
                        "optimized_model_provenance": res.get("optimized_model_provenance", {}),
                        "actual_fitted_n_components_by_outer_fold": res.get("actual_fitted_n_components_by_outer_fold", []),
                        "calibration_domain": res.get("calibration_domain"),
                        "outlier_diagnostic_status": res.get("outlier_diagnostic_status", {}),
                        "representative_selection_policy": res.get("representative_selection_policy"),
                        "representative_external_r2": res.get("representative_r2_ext"),
                        "exploratory_external_best_repeat_index_zero_based": res.get("external_best_repeat_index_zero_based"),
                        "exploratory_external_best_r2": res.get("best_r2_ext"),
                        "external_best_selection_status": external_best_selection_status(res),
                        "external_best_role": res.get("external_best_selection_role"),
                        "averaged_quality": summarize_predictive_quality(res),
                        "rmsec_tolerance": _configured_error_tolerance(res, "rmsec_tolerance"),
                        "rmsep_tolerance": _configured_error_tolerance(res, "rmsep_tolerance"),
                        "independence_diagnostics": res.get("independence_diagnostics", {}),
                        "representative_note": "Representative chosen without metric inspection; final model family should be frozen by calibration-only nested Q2 before untouched external evaluation.",
                    },
                    "version": "closed_pipeline_gen_v5",
                    "format_version": MODEL_FORMAT,
                    "saving_distribution": self._distribution_name(),
                }
                joblib.dump(payload, path)
                messagebox.showinfo(
                    "Success",
                    f"Full pipeline model saved to:\n{path}\n\nPrediction will automatically apply the same preprocessing, feature selection, and scaling.",
                )
            except Exception as e:
                import traceback

                self._log("Save model exception traceback:\n" + traceback.format_exc())
                messagebox.showerror("Error", str(e))

        ttk.Button(dialog, text="Save", command=do_save).pack(pady=10)

    def _select_and_load_saved_model(self):
        """Load and validate a trusted model before asking for prediction data."""
        path = filedialog.askopenfilename(
            title="Select TRUSTED saved model (joblib can execute code)",
            filetypes=[("Joblib", "*.joblib")],
        )
        if not path:
            return None
        try:
            model_sha256 = hashlib.sha256(Path(path).read_bytes()).hexdigest()
            import joblib

            payload = joblib.load(path)
        except Exception as exc:
            messagebox.showerror("Error", f"Could not read/load model:\n{exc}")
            return None
        if not isinstance(payload, dict):
            messagebox.showerror(
                "Invalid model file",
                "This joblib file is not a model payload dictionary.",
            )
            return None
        environment_warning = saved_model_environment_warning(payload)
        build_warning = saved_model_application_build_warning(payload)
        compatibility_warning = "\n\n".join(
            warning for warning in (environment_warning, build_warning) if warning
        )
        if compatibility_warning:
            self._log(compatibility_warning)
            messagebox.showwarning(
                "Saved-model compatibility warning", compatibility_warning, parent=self.root
            )
        fmt = payload.get("format_version")
        if fmt and fmt not in {"RAP_MODEL_5", "RAP_MODEL_6", "RAP_MODEL_7"}:
            messagebox.showerror(
                "Unsupported model format",
                f"Saved format {fmt} is not supported by this version.",
            )
            return None
        origin = payload.get("saving_distribution")
        if origin and origin != self._distribution_name():
            messagebox.showerror(
                "Distribution mismatch",
                f"This model was saved by the {origin} distribution and contains classes "
                "tied to it. Load it with that distribution.",
            )
            return None
        return payload, model_sha256

    def _select_prediction_input(self, feature_names):
        """Read prediction rows and require explicit confirmation for positional fallback."""
        x_path = filedialog.askopenfilename(
            title="Select new data file (CSV/XLSX) — same predictor columns as training",
            filetypes=[("CSV/Excel", "*.csv *.xlsx")],
        )
        if not x_path:
            return None
        input_sha256 = hashlib.sha256(Path(x_path).read_bytes()).hexdigest()
        df_new = (
            pd.read_csv(x_path)
            if x_path.lower().endswith(".csv")
            else pd.read_excel(x_path)
        )
        # Source-row identifiers are physical positions, never arbitrary index labels.
        df_new = df_new.reset_index(drop=True)
        validate_prediction_schema(df_new, feature_names)
        if feature_names and not all(f in df_new.columns for f in feature_names):
            if len(df_new.columns) < len(feature_names):
                messagebox.showerror(
                    "Error", "New file has fewer columns than the model expects."
                )
                return None
            confirmed = messagebox.askyesno(
                "Column Alignment Warning",
                "Column names do not match the model.\n\n"
                "Do you want to use the first N columns in positional order?\n"
                "(Only do this if you are sure the column order exactly matches the "
                "original training file.)",
                parent=self.root,
            )
            if not confirmed:
                messagebox.showinfo(
                    "Cancelled",
                    "Prediction cancelled. Please provide a file with matching column names.",
                    parent=self.root,
                )
                return None
            df_aligned = df_new.iloc[:, : len(feature_names)].copy()
            df_aligned.columns = feature_names
            df_new = df_aligned
        return df_new, input_sha256

    def _clean_prediction_input_with_warning(self, df_new, feature_names):
        cleaned, predictor_cols, n_bad_cells = clean_prediction_input(
            df_new, feature_names
        )
        if n_bad_cells > 0:
            messagebox.showwarning(
                "Non-numeric values",
                f"{n_bad_cells} cell(s) in the predictor columns could not be converted "
                "to numbers and were set to missing.\n\n"
                "Common causes: sample-name columns, text headers, empty cells, or "
                "decimal commas.\nRows that still contain missing values will be skipped.",
                parent=self.root,
            )
        return cleaned, predictor_cols

    @guard_models_busy
    def predict_new_samples(self):
        self._log(
            "Security note: joblib/pickle files can execute code on load; only load trusted files."
        )
        loaded = self._select_and_load_saved_model()
        if loaded is None:
            return
        payload, model_sha256 = loaded
        feature_names = list(payload.get("feature_names", []))
        try:
            selected = self._select_prediction_input(feature_names)
            if selected is None:
                return
            df_new, input_sha256 = selected
            df_new, predictor_cols = self._clean_prediction_input_with_warning(
                df_new, feature_names
            )
            preds, idx = predict_with_saved_payload(payload, df_new)
            out, skipped, prediction_metadata = build_prediction_output_tables(
                df_new,
                idx,
                preds,
                predictor_cols,
                payload,
                model_sha256=model_sha256,
                input_sha256=input_sha256,
            )
            domain_status = out.get("Calibration_Domain_Status", pd.Series(dtype=str))
            n_outside_domain = int((domain_status == "outside_stored_calibration_ranges").sum())
            if n_outside_domain:
                messagebox.showwarning(
                    "Calibration-domain extrapolation",
                    f"{n_outside_domain} predicted row(s) contain predictor values outside the stored training ranges. "
                    "Predictions will be exported and flagged, but require extrapolation caution. "
                    "Range checking alone does not establish validity.",
                    parent=self.root,
                )
            save_path = filedialog.asksaveasfilename(
                defaultextension=".xlsx", filetypes=[("Excel", "*.xlsx")]
            )
            if not save_path:
                return
            overflow_path = write_prediction_workbook(
                save_path, out, skipped, prediction_metadata
            )
            self._log(
                f"Prediction audit: {len(out)} predicted row(s), "
                f"{len(skipped)} skipped row(s); source positions and reasons exported. "
                f"Lossless overflow companion: {overflow_path.name}."
            )
            messagebox.showinfo(
                "Success",
                f"Predictions (closed pipeline) saved to:\n{save_path}\n\n"
                f"Predicted rows: {len(out)}; skipped rows: {len(skipped)}.\n"
                "The workbook includes Predictions, Skipped_Rows, and Prediction_Metadata sheets.\n"
                f"Lossless overflow companion:\n{overflow_path}",
            )
        except Exception as exc:
            import traceback

            self._log("Prediction exception traceback:\n" + traceback.format_exc())
            messagebox.showerror("Prediction Error", str(exc))

    @guard_models_busy
    def export_importances(self):
        if not self.detailed_results:
            messagebox.showwarning("Warning", "Please run models first!")
            return
        path = filedialog.asksaveasfilename(
            defaultextension=".xlsx", filetypes=[("Excel", "*.xlsx")]
        )
        if not path:
            return
        try:
            with pd.ExcelWriter(path, engine="openpyxl") as writer:
                exported_models = 0
                for name, res in self.detailed_results.items():
                    feats = res.get("feature_names", [])
                    coefs = res.get("importance_values", res.get("coefficients", []))
                    vip = res.get("vip_scores")
                    if len(feats) == 0 or len(coefs) == 0:
                        continue
                    basis = res.get("importance_basis") or "unavailable"
                    data = {
                        "Feature": feats,
                        "Importance_or_Standardized_Value": coefs,
                        "Abs_Value": np.abs(coefs),
                        "Importance_Basis": basis,
                    }
                    if vip is not None and len(vip) == len(feats):
                        data["VIP"] = vip
                    else:
                        # Simple univariate |correlation| with y as a universal importance proxy
                        try:
                            y_ref = res.get("y_train")
                            X_ref = res.get("Xtr")
                            if (
                                y_ref is not None
                                and X_ref is not None
                                and X_ref.shape[1] == len(feats)
                            ):
                                corrs = []
                                for j in range(X_ref.shape[1]):
                                    if np.std(X_ref[:, j]) == 0 or np.std(y_ref) == 0:
                                        corrs.append(0.0)
                                    else:
                                        c = np.corrcoef(X_ref[:, j], y_ref)[0, 1]
                                        corrs.append(
                                            0.0 if not np.isfinite(c) else abs(c)
                                        )
                                data["Univariate_AbsCorr"] = corrs
                        except Exception:
                            pass
                    df = pd.DataFrame(data).sort_values("Abs_Value", ascending=False)
                    df.insert(0, "Model", name)
                    _write_excel_table(df, writer, name)
                    exported_models += 1
                if exported_models == 0:
                    _write_excel_table(
                        pd.DataFrame({
                            "Status": ["no_importance_values_available"],
                            "Note": ["No model had a nonempty feature/importance vector."],
                        }),
                        writer,
                        "Run_Outcome",
                    )
            overflow_path = _save_excel_overflow_sidecar(writer, path)
            messagebox.showinfo(
                "Success",
                f"Feature importances/coefficients exported to:\n{path}\n"
                f"Lossless overflow companion:\n{overflow_path}",
            )
        except Exception as e:
            messagebox.showerror("Error", str(e))


if __name__ == "__main__":
    try:
        root = tk.Tk()
        app = RegressionAnalyzerApp(root)
        root.mainloop()
    except Exception as exc:
        try:
            messagebox.showerror(
                "Regression Analyzer Pro", f"The application could not open:\n\n{exc}"
            )
        except Exception:
            print("The application could not open:", exc)
        raise
