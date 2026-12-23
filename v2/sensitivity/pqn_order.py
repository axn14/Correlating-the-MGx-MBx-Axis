"""Sensitivity (Phase 1 audit, 2026-11-30): order of log10 and PQN for Yachida metabolites.

utils.transform_metabolites does log10(x + 1) first, then subtracts each sample's median
log-deviation from the reference profile (PQN on the log scale). Because log is monotone,
log10 of the median quotient equals the median log-quotient, so the only departure from
linear-scale PQN is the +1 pseudocount inside the log. Alternatives tested here:

  as_run   log10(x + 1) -> log-scale PQN -> floor            (utils.transform_metabolites)
  linear   linear PQN (median of x / ref over the >= 95% detected reference set)
           -> log10(x / q + 1) -> floor
  logx     log10(x) -> log-scale PQN -> floor  (exact PQN, no pseudocount)

Then NB02's own steps on the 277 primary samples: Mann-Whitney + adjusted linear model
(utils.differential_abundance, utils.clr_lm_da, NB02 merge_da rule) for Healthy vs Early
and Healthy vs Advanced, and the partial Spearman grid (utils.partial_spearman_grid,
500 top-variance species, NB02 covariates), restricted to the run's 47 targets
(the candidate pool: target pairs at BH q < 0.05 over the full grid).

Inputs: NB01's filtered tables (Results/intermediate/preprocessed_data_v2.pkl) and the
current harmonized metadata (with the depth proxy). The as_run setting must reproduce the
run's robust DA sets and partial rho before the alternatives are reported.
Tier consequences need NB03/NB06 (class O) and are NOT computed here.
Out: v2/sensitivity/out/pqn_order_{summary.tsv,da.tsv}
"""
from __future__ import annotations
import pickle
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
HERE = Path(__file__).resolve().parent
V2 = HERE.parent
sys.path.insert(0, str(V2))
import utils  # noqa: E402
DS = "YACHIDA-CRC-2019"
RUN = Path("D:/KI Research-dardel/20261112T100147Z_fb7bf68/Results/tables")


def floor_out(Ln, detected, cols, samples):
    floor = np.nanmin(np.where(detected, Ln, np.nan), axis=0) - np.log10(2.0)
    out = pd.DataFrame(np.where(detected, Ln, floor[None, :]), columns=cols)
    out.insert(0, "Sample", samples)
    return out


def transform(df, how):
    if how == "as_run":
        return utils.transform_metabolites(df)[0]
    cols = [c for c in df.columns if c != "Sample"]
    X = df[cols].apply(pd.to_numeric, errors="coerce").to_numpy(float)
    det = np.isfinite(X) & (X > 0)
    ref = det.mean(axis=0) >= utils.MTB_REFERENCE_DETECTION
    Xn = np.where(det, X, np.nan)
    if how == "linear":
        refp = np.nanmedian(Xn[:, ref], axis=0)
        q = np.nanmedian(Xn[:, ref] / refp, axis=1)
        Ln = np.log10(Xn / q[:, None] + 1.0)
    elif how == "logx":
        L = np.log10(Xn)
        refp = np.nanmedian(L[:, ref], axis=0)
        Ln = L - np.nanmedian(L[:, ref] - refp, axis=1)[:, None]
    return floor_out(Ln, det, cols, df["Sample"].values)


def merge_da(mw, lm):
    l = lm[["Feature", "Coef", "QValue"]].rename(columns={"Coef": "Coef_adj", "QValue": "QValue_adj"})
    out = mw.merge(l, on="Feature", how="left")
    out["Robust"] = ((out["QValue"] < utils.FDR_THRESHOLD) & (out["QValue_adj"] < utils.FDR_THRESHOLD)
                     & (np.sign(out["MeanDiff"]) == np.sign(out["Coef_adj"])))
    return out


def main() -> None:
    p = pickle.load(open(utils.RESULTS_DIR / "intermediate" / "preprocessed_data_v2.pkl", "rb"))
    raw = utils.load_all_datasets()[DS]["metadata"]
    meta = utils.harmonize_metadata(raw, DS)
    pm = utils.primary_mask(meta)
    meta_p = meta[pm].reset_index(drop=True)
    assert len(meta_p) == 277
    prim = set(meta_p["Sample"].astype(str))
    spc = p["transformed_species"][DS]
    spc = spc[spc["Sample"].astype(str).isin(prim)].reset_index(drop=True)
    cols = [c for c in spc.columns if c != "Sample"]
    top = spc[cols].var().nlargest(utils.MAX_SPECIES_REDUCED).index.tolist()
    spc = spc[["Sample"] + top]
    covars = [c for c in utils.YACHIDA_COMPLETE_CONFOUNDERS if c in meta_p.columns
              and meta_p[c].notna().mean() > 0.5 and meta_p[c].nunique(dropna=True) > 1]
    reg = pd.read_csv(V2 / "targets" / "out" / "target_registry.tsv", sep="\t")
    targets = set(reg["target"])
    run_da = pd.read_csv(RUN / "differential_abundance_v2.csv")
    run_da = run_da[(run_da.Dataset == DS) & (run_da.Assay == "metabolites")]
    run_pc = pd.read_csv(RUN / f"{DS}_metabolome_partial_correlations_v2.csv")

    rows, das = [], []
    for how in ("as_run", "linear", "logx"):
        mtb_all = transform(p["filtered_mtb"][DS], how)
        mtb = mtb_all[mtb_all["Sample"].astype(str).isin(prim)].reset_index(drop=True)
        rob = {}
        for g2 in ("Early_CRC", "Advanced_CRC"):
            mw = utils.differential_abundance(mtb, meta_p, "Healthy", g2, group_col="Stage.Group")
            lm = utils.clr_lm_da(mtb, meta_p, "Healthy", g2, group_col="Stage.Group",
                                 covars=covars, already_clr=True, bias_correct=False)
            m = merge_da(mw, lm)
            rob[g2] = set(m.loc[m.Robust, "Feature"])
            m["setting"], m["comparison"] = how, f"Healthy_vs_{g2}"
            das.append(m)
        # partial Spearman grid
        mcols = [c for c in mtb.columns if c != "Sample"]
        md = meta_p.copy()
        cv = []
        for c in covars:
            if c == "Gender":
                md["Gender_num"] = (md["Gender"].astype(str).str.lower() == "male").astype(float); cv.append("Gender_num")
            else:
                md[c] = pd.to_numeric(md[c], errors="coerce"); cv.append(c)
        mg = (spc.rename(columns={c: f"S__{c}" for c in top})
              .merge(mtb.rename(columns={c: f"M__{c}" for c in mcols}), on="Sample")
              .merge(md[["Sample"] + cv], on="Sample").dropna(subset=cv))
        r, pv = utils.partial_spearman_grid(mg[[f"S__{s}" for s in top]].to_numpy(float),
                                            mg[[f"M__{m}" for m in mcols]].to_numpy(float),
                                            mg[cv].to_numpy(float))
        ii, jj = np.where(~np.isnan(r))
        pc = pd.DataFrame({"Species": [top[i] for i in ii], "Metabolite": [mcols[j] for j in jj],
                           "Rho_partial": r[ii, jj], "P": pv[ii, jj]})
        pc["Q"] = multipletests(pc["P"], method="fdr_bh")[1]
        pool = pc[(pc.Q < utils.FDR_THRESHOLD) & pc.Metabolite.isin(targets)]
        if how == "as_run":
            for g2 in ("Early_CRC", "Advanced_CRC"):
                rr = set(run_da.loc[(run_da.Comparison == f"Healthy_vs_{g2}") & (run_da.Robust == True), "Feature"])  # noqa: E712
                assert rob[g2] == rr, (g2, rob[g2] ^ rr)
            chk = pc.merge(run_pc, on=["Species", "Metabolite"], suffixes=("", "_run"))
            assert len(chk) == len(run_pc) and np.allclose(chk.Rho_partial, chk.Rho_partial_run, atol=1e-9), \
                "partial Spearman does not reproduce the run"
            base_pool = set(zip(pool.Species, pool.Metabolite)); base_rob = rob
            print("as_run reproduces the run's robust DA sets and partial rho exactly")
        pset = set(zip(pool.Species, pool.Metabolite))
        u = rob["Early_CRC"] | rob["Advanced_CRC"]
        bu = base_rob["Early_CRC"] | base_rob["Advanced_CRC"]
        rows.append({"setting": how, "robust_early": len(rob["Early_CRC"]),
                     "robust_advanced": len(rob["Advanced_CRC"]), "robust_union": len(u),
                     "union_lost_vs_run": ";".join(sorted(bu - u)), "union_gained_vs_run": ";".join(sorted(u - bu)),
                     "candidate_pool_pairs": len(pset), "pool_shared_with_run": len(pset & base_pool),
                     "pool_lost": len(base_pool - pset), "pool_gained": len(pset - base_pool),
                     "grid_q05_pairs": int((pc.Q < utils.FDR_THRESHOLD).sum())})
    s = pd.DataFrame(rows)
    s.to_csv(HERE / "out" / "pqn_order_summary.tsv", sep="\t", index=False)
    pd.concat(das).to_csv(HERE / "out" / "pqn_order_da.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 200)
    print(s.to_string(index=False))


if __name__ == "__main__":
    main()

