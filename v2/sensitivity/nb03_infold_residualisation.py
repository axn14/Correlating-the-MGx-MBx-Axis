"""Sensitivity (critical review 2026-12-16, item B4; revision plan Phase 2.3): how much of NB03's
nested AUC comes from residualising and median-splitting each target on all 277 samples before
cross-validation.

As run (NB03 cells c12-pipeline-blocks and the benchmark loop): each target is the OLS residual
of the metabolite on the confounders, fitted on all samples, and split at its all-sample median.
Nested CV then scores it, so every outer test fold helped set both the regression and the
threshold. Methods (02_methods.md, "computed once on all 277 samples") and Limitations
(04_discussion.md, "an amount we have not quantified") disclose this as an unmeasured optimism.

In-fold: inside each outer fold the OLS is fitted on the training samples only and applied to
both sides, and the threshold is the median of the training residuals. Everything else is held
fixed:
- the same outer partition: StratifiedKFold(5, shuffle, seed 42) on the as-run label. The
  partition uses no species information, and fixing it isolates the effect being measured;
- the same RandomizedSearchCV (10 draws, 3 inner folds, seed 42) and XGBoost settings. The
  inner folds use the outer-training labels, since nested CV treats the outer training set as
  the whole data;
- the confounder imputation, as run. It is fitted on the confounders alone and carries no
  target information.
The permutation test is not refitted. It permutes the as-run label over fixed folds, so this
choice does not touch it (Methods).

Estimand, fixed before running: per target, delta = AUC_nested(in-fold) - AUC_nested(as run),
both computed here on the same machine and inputs. Reported: mean, median and range of delta
over the run's modelled targets, and the number of targets whose species model no longer beats
the confounders alone on the adjusted split (evidence_tools.confounder_unattributable), with
the confounder AUC also computed in-fold.

Nothing is reimplemented that the run defined. The helpers (build_feature_matrix,
confounder_view, binarize_target, nested_cv_auc, make_pipeline, make_model, XGB_PARAM_DIST,
build_fold_cache, run_cv_auc_cached) are executed from the notebook's own cell
"c12-pipeline-blocks". Asserted before any in-fold number is reported:
1. inputs: per target N, N_high, N_low and R2_confounders equal the run's table (R2 to 1e-9);
2. the in-fold label function, given all samples as the training set, reproduces the run's
   label exactly;
3. the per-fold routine used for the in-fold arm, given the as-run labels, reproduces the
   notebook's nested_cv_auc exactly (checked on the first target).
The run's own AUC_nested is NOT asserted. A run on other hardware differs by up to 0.041 on
the same inputs (CONTRACTS, "A run on different hardware is a new run"), so the as-run arm is
recomputed here and its gap to the published value is reported beside the delta.

Inputs: --root must hold Results/intermediate/preprocessed_data_reduced_v2.pkl made by
NB01 to NB02 at the run's commit (fb7bf68, inputs digest ee46c380ee09). Check 1 fails on any
other pickle.

Run:  .venv/Scripts/python.exe -X utf8 v2/sensitivity/nb03_infold_residualisation.py --root <root>
Out:  v2/sensitivity/out/nb03_infold_residualisation{,_summary}.tsv
"""
from __future__ import annotations

import argparse
import json
import pickle
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
V2 = HERE.parent
sys.path.insert(0, str(V2))
import evidence_tools as et  # noqa: E402
import utils  # noqa: E402

NB03 = V2 / "03_ml_benchmarking.ipynb"
HELPER_CELL = "c12-pipeline-blocks"
RUN_TABLES = Path("D:/KI Research-dardel/20261112T100147Z_fb7bf68/Results/tables")
CRC_DS = "YACHIDA-CRC-2019"
N_OUTER, N_ITER, N_INNER, SEED = 5, 10, 3, 42  # NB03's defaults; the run's profile was empty
OUT = HERE / "out"

PRELUDE = """
import numpy as np
import pandas as pd
from sklearn.experimental import enable_iterative_imputer  # noqa: F401
from sklearn.impute import IterativeImputer
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import Pipeline
from joblib import Parallel, delayed, parallel_backend
from sklearn.model_selection import StratifiedKFold, RandomizedSearchCV
from sklearn.metrics import roc_curve, auc
from xgboost import XGBClassifier
import utils
"""


def load_helpers(conf_cols: list[str]) -> dict:
    nb = json.loads(NB03.read_text(encoding="utf-8"))
    cells = [c for c in nb["cells"] if c.get("id") == HELPER_CELL]
    assert len(cells) == 1, f"expected one cell {HELPER_CELL!r} in {NB03.name}"
    ns: dict = {"CONF_COLS": conf_cols}
    exec(compile(PRELUDE, "prelude", "exec"), ns)
    exec(compile("".join(cells[0]["source"]), f"{NB03.name}:{HELPER_CELL}", "exec"), ns)
    return ns


def infold_labels(y_raw, Z, tr, te):
    """OLS on the training rows only (same design as utils.residualise_on_confounders),
    applied to both sides; threshold = median of the training residuals."""
    design = np.column_stack([np.ones(len(y_raw)), Z])
    beta, *_ = np.linalg.lstsq(design[tr], y_raw[tr], rcond=None)
    r = y_raw - design @ beta
    thr = float(np.median(r[tr]))
    return (r[tr] > thr).astype(int), (r[te] > thr).astype(int)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, required=True,
                    help="project root holding Results/intermediate/preprocessed_data_reduced_v2.pkl")
    ap.add_argument("--n-jobs", type=int, default=8)
    ap.add_argument("--max-targets", type=int, default=None, help="smoke run only")
    a = ap.parse_args()
    t0 = time.time()

    with open(a.root / "Results" / "intermediate" / "preprocessed_data_reduced_v2.pkl", "rb") as f:
        prep = pickle.load(f)
    spc = prep["transformed_species"][CRC_DS].copy()
    mtb = prep["transformed_mtb"][CRC_DS].copy()
    meta_h = prep["harmonized_meta"][CRC_DS].copy()
    conf_df = utils.build_confounder_matrix(meta_h)
    conf_cols = [c for c in conf_df.columns if c != "Sample"]
    h = load_helpers(conf_cols)
    from sklearn.metrics import auc as _auc, roc_curve
    from sklearn.model_selection import RandomizedSearchCV, StratifiedKFold
    from sklearn.preprocessing import StandardScaler
    from joblib import parallel_backend

    def fold_auc(y_true, proba):
        if len(np.unique(y_true)) < 2:
            return np.nan
        fpr, tpr, _ = roc_curve(y_true, proba)
        return float(_auc(fpr, tpr))

    def nested_fold(X, tr, te, ytr, yte):
        """The body of NB03's nested_cv_auc for one outer fold, with labels supplied."""
        search = RandomizedSearchCV(
            h["make_pipeline"](random_state=SEED), h["XGB_PARAM_DIST"], n_iter=N_ITER,
            scoring="roc_auc", cv=StratifiedKFold(n_splits=N_INNER, shuffle=True, random_state=SEED),
            random_state=SEED, n_jobs=a.n_jobs, refit=True)
        with parallel_backend("threading", n_jobs=a.n_jobs):
            search.fit(X[tr], ytr)
        return fold_auc(yte, search.predict_proba(X[te])[:, 1])

    def conf_fold(Z, tr, te, ytr, yte):
        """NB03's confounders-only model (fixed parameters, scaled per fold)."""
        sc = StandardScaler().fit(Z[tr])
        m = h["make_model"](None, random_state=SEED, n_jobs=1)
        m.fit(sc.transform(Z[tr]), ytr)
        return fold_auc(yte, m.predict_proba(sc.transform(Z[te]))[:, 1])

    bench = pd.read_csv(RUN_TABLES / "ml_benchmark_dysregulated_metabolites_v2.csv").set_index("Metabolite")
    targets = list(bench.index)[: a.max_targets] if a.max_targets else list(bench.index)
    print(f"{len(targets)} targets from the run's benchmark table; {a.n_jobs} workers")

    rows = []
    for k, t in enumerate(targets):
        b = bench.loc[t]
        X, y, _, _ = h["build_feature_matrix"](spc, mtb, t, conf_df)
        y_raw, Z = h["confounder_view"](spc, mtb, t, conf_df)
        y_bin = h["binarize_target"](y)
        r2 = 1.0 - float(np.var(y)) / float(np.var(y_raw))
        # check 1: inputs are the run's
        assert (len(y_bin), int(y_bin.sum()), int(len(y_bin) - y_bin.sum())) == \
            (int(b.N), int(b.N_high), int(b.N_low)), (t, "N / N_high / N_low differ from the run")
        assert abs(r2 - float(b.R2_confounders)) < 1e-9, (t, r2, b.R2_confounders)
        # check 2: the in-fold label function on all samples is the run's label
        allidx = np.arange(len(y_raw))
        assert (infold_labels(y_raw, Z, allidx, allidx)[0] == y_bin).all(), (t, "label identity")

        asrun, _ = h["nested_cv_auc"](X, y_bin, n_outer=N_OUTER, n_iter=N_ITER, inner=N_INNER,
                                      random_state=SEED, n_jobs=a.n_jobs)
        conf_asrun = float(h["run_cv_auc_cached"](h["build_fold_cache"](Z, y_bin, n_splits=N_OUTER),
                                                  y_bin)[2].mean())
        folds = list(StratifiedKFold(n_splits=N_OUTER, shuffle=True, random_state=SEED).split(X, y_bin))
        if k == 0:  # check 3: the per-fold routine reproduces nested_cv_auc exactly
            same = [nested_fold(X, tr, te, y_bin[tr], y_bin[te]) for tr, te in folds]
            assert np.array_equal(np.array(same), asrun), ("per-fold routine", same, asrun)
            print(f"check 3 OK: per-fold routine reproduces nested_cv_auc on {b.Short_name}")
        infold, conf_infold, pos_te = [], [], []
        for tr, te in folds:
            ytr, yte = infold_labels(y_raw, Z, tr, te)
            infold.append(nested_fold(X, tr, te, ytr, yte))
            conf_infold.append(conf_fold(Z, tr, te, ytr, yte))
            pos_te.append(float(yte.mean()))
        auc_in, conf_in = float(np.nanmean(infold)), float(np.nanmean(conf_infold))
        rows.append({
            "Metabolite": t, "Short_name": b.Short_name, "N": int(b.N),
            "Perm_qvalue_run": float(b.Perm_qvalue),
            "AUC_nested_run": float(b.AUC_nested),
            "AUC_nested_asrun_here": float(asrun.mean()),
            "AUC_nested_infold": auc_in,
            "delta_infold_minus_asrun": auc_in - float(asrun.mean()),
            "AUC_conf_adj_run": float(b.AUC_confounders_adjusted),
            "AUC_conf_adj_asrun_here": conf_asrun,
            "AUC_conf_adj_infold": conf_in,
            "Unattributable_run": et.confounder_unattributable(b.AUC_nested, b.AUC_confounders_adjusted),
            "Unattributable_asrun_here": et.confounder_unattributable(asrun.mean(), conf_asrun),
            "Unattributable_infold": et.confounder_unattributable(auc_in, conf_in),
            "Test_high_share_min": min(pos_te), "Test_high_share_max": max(pos_te),
            "Infold_folds_scored": int(np.isfinite(infold).sum()),
        })
        r = rows[-1]
        print(f"{k + 1:2d}/{len(targets)} {str(b.Short_name)[:34]:34s} run {r['AUC_nested_run']:.3f} "
              f"as-run {r['AUC_nested_asrun_here']:.3f} in-fold {auc_in:.3f} "
              f"delta {r['delta_infold_minus_asrun']:+.3f}  conf {conf_asrun:.3f}/{conf_in:.3f}  "
              f"({time.time() - t0:.0f} s)", flush=True)

    d = pd.DataFrame(rows)
    sig = d["Perm_qvalue_run"] < utils.FDR_THRESHOLD
    dl = d["delta_infold_minus_asrun"]
    gap = d["AUC_nested_asrun_here"] - d["AUC_nested_run"]
    summ = {
        "n_targets": len(d), "n_q_lt_0.05": int(sig.sum()),
        "delta_mean": dl.mean(), "delta_median": dl.median(), "delta_min": dl.min(), "delta_max": dl.max(),
        "delta_mean_q_lt_0.05": dl[sig].mean(), "delta_median_q_lt_0.05": dl[sig].median(),
        "n_delta_below_-0.02": int((dl < -0.02).sum()),
        "hardware_gap_mean_abs": gap.abs().mean(), "hardware_gap_max_abs": gap.abs().max(),
        "auc_infold_mean": d["AUC_nested_infold"].mean(), "auc_asrun_here_mean": d["AUC_nested_asrun_here"].mean(),
        "unattributable_run": int(d["Unattributable_run"].sum()),
        "unattributable_asrun_here": int(d["Unattributable_asrun_here"].sum()),
        "unattributable_infold": int(d["Unattributable_infold"].sum()),
        "newly_unattributable_infold_q_lt_0.05": ";".join(
            d.loc[sig & d["Unattributable_infold"] & ~d["Unattributable_run"], "Short_name"].astype(str)),
        "runtime_s": round(time.time() - t0),
    }
    OUT.mkdir(exist_ok=True)
    suffix = "_smoke" if a.max_targets else ""
    d.to_csv(OUT / f"nb03_infold_residualisation{suffix}.tsv", sep="\t", index=False)
    pd.Series(summ).to_frame("value").to_csv(OUT / f"nb03_infold_residualisation{suffix}_summary.tsv", sep="\t")
    print(pd.Series(summ).to_string())


if __name__ == "__main__":
    main()
