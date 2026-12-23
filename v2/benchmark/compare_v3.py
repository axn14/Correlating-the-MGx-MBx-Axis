"""CONTRACTS 5d-vii(4): compare MelonnPan and MIMOSA2 with the evidence-class framework.

B1  prediction: targets MelonnPan predicts (q < 0.05) vs targets with NB03 predictive support,
    and the Spearman correlation between MelonnPan's CV rho and NB03's nested AUC.
B2  species shortlists: per target, species each tool names vs our candidate pairs and our
    Supported-or-better links (overlap counts and Jaccard).
      MelonnPan names a species when its weight is positive.
      MIMOSA2 names a species when its contribution share is >= 0.05 for a target it fits
      with q < 0.1.
B3  independent confirmation: among candidate pairs where class X (and separately G) is
    available, the support rate of pairs a tool names vs pairs it does not (Fisher's exact test).
B4  positive controls: R. gnavus for tryptamine and phenethylamine, V. atypica for putrescine.

Run:  python v2/benchmark/compare_v3.py
Out:  v2/benchmark/outputs/benchmark_comparison.tsv, benchmark_summary.json
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
V2 = HERE.parent
OUT = HERE / "outputs"
RUN = Path("D:/KI Research-dardel/20261112T100147Z_fb7bf68/Results/tables")
MIMOSA_SHARE, MIMOSA_Q, MELON_Q = 0.05, 0.1, 0.05
CONTROLS = [("Ruminococcus_B gnavus", "C00398_Tryptamine"),
            ("Ruminococcus_B gnavus", "C05332_Phenethylamine"),
            ("Veillonella atypica", "C00134_Putrescine")]


def load():
    d = pd.read_csv(RUN / "final_evidence_classes_v2.csv", low_memory=False)
    t = d[d["Target_label"] != "not_a_target"].copy()
    t["tier"] = t["Tier_class"].str.split(" (", regex=False).str[0]
    t["O"] = t["Classes_supporting"].fillna("").str.contains("O")
    reg = pd.read_csv(V2 / "targets" / "out" / "target_registry.tsv", sep="\t")
    summ = pd.read_csv(OUT / "melonnpan" / "MelonnPan_Training_Summary.txt", sep="\t")
    w = pd.read_csv(OUT / "melonnpan" / "MelonnPan_Trained_Weights.txt", sep="\t").set_index("ID")
    w = w.drop(index="Intercept", errors="ignore")
    vs = pd.read_csv(OUT / "mimosa2_varShares.tsv", sep="\t")
    md = pd.read_csv(OUT / "mimosa2_modelData.tsv", sep="\t")
    mp = pd.read_csv(V2 / "micom" / "out" / "cohort_species_agora2.tsv", sep="\t")
    mp = mp[mp["in_agora2"]]
    model2sp = {p.replace("\\", "/").split("/")[-1][:-5]: s for s, p in zip(mp["species"], mp["path"])}
    return t, reg, summ, w, vs, md, model2sp


def main() -> None:
    t, reg, summ, w, vs, md, model2sp = load()
    kegg2target = dict(zip(reg["kegg"].dropna(), reg.dropna(subset=["kegg"])["target"]))

    # B1
    nb03 = reg.set_index("target")
    nb03_pred = set(nb03.index[(nb03["perm_q"] < 0.05) & (~nb03["confounder_unattributable"])])
    mp_pred = set(summ.loc[summ["Q.value"] < MELON_Q, "ID"])
    both = summ[summ["ID"].isin(nb03.index)].set_index("ID")
    rho_auc = stats.spearmanr(both["Spearman"], nb03.loc[both.index, "auc_model"])
    b1 = {"targets": int(len(reg)), "melonnpan_predicted": len(mp_pred), "nb03_predictive": len(nb03_pred),
          "both": len(mp_pred & nb03_pred), "melonnpan_only": len(mp_pred - nb03_pred),
          "nb03_only": len(nb03_pred - mp_pred),
          "spearman_melonnpan_rho_vs_nb03_auc": round(float(rho_auc.statistic), 3),
          "p": float(rho_auc.pvalue), "n_for_correlation": int(len(both)),
          "note": "MelonnPan reports only metabolites it predicts at q < 0.05, so the correlation "
                  "covers those targets only."}

    # named species per tool
    mel = {(sp, met) for met in w.columns for sp in w.index[w[met] > 0]}
    fit_ok = set(md.loc[md["FDRAdj"] < MIMOSA_Q, "compound"])
    vsel = vs[vs["compound"].isin(fit_ok) & (vs["VarShare"] >= MIMOSA_SHARE)]
    mim = {(model2sp.get(r.Species), kegg2target.get(r.compound.split("[")[0]))
           for r in vsel.itertuples()}
    mim = {p for p in mim if None not in p}

    pairs = t[["Species", "Metabolite", "tier", "O", "Target_label",
               "Source_replication_species_available", "Source_replication_species_support",
               "Source_gene_level_available", "Source_gene_level_support"]].copy()
    pairs["melonnpan"] = [(s, m) in mel for s, m in zip(pairs["Species"], pairs["Metabolite"])]
    pairs["mimosa2"] = [(s, m) in mim for s, m in zip(pairs["Species"], pairs["Metabolite"])]
    pairs["supported_plus"] = pairs["tier"].isin(["Supported", "Conclusive"])
    pairs.to_csv(OUT / "benchmark_comparison.tsv", sep="\t", index=False)

    # B2
    cand = set(zip(t["Species"], t["Metabolite"]))
    supp = set(zip(pairs.loc[pairs["supported_plus"], "Species"], pairs.loc[pairs["supported_plus"], "Metabolite"]))
    def overlap(named):
        jac = []
        for met in t["Metabolite"].unique():
            a = {p for p in named if p[1] == met}
            b = {p for p in supp if p[1] == met}
            if a or b:
                jac.append(len(a & b) / len(a | b))
        return {"named_pairs": len(named), "named_in_candidate_pool": len(named & cand),
                "named_and_supported_plus": len(named & supp), "supported_plus_total": len(supp),
                "median_jaccard_vs_supported_plus": round(float(np.median(jac)), 3) if jac else None,
                "targets_with_any_named": len({p[1] for p in named})}
    b2 = {"melonnpan": overlap(mel), "mimosa2": overlap(mim),
          "mimosa2_targets_fit_q_lt_0.1": sorted(fit_ok)}

    # B3
    def confirm(tool, cls):
        a = pairs[pairs[f"Source_{cls}_available"]]
        tab = [[int((a[tool] & a[f"Source_{cls}_support"]).sum()), int((a[tool] & ~a[f"Source_{cls}_support"]).sum())],
               [int((~a[tool] & a[f"Source_{cls}_support"]).sum()), int((~a[tool] & ~a[f"Source_{cls}_support"]).sum())]]
        if tab[0][0] + tab[0][1] == 0:
            return {"named_assessable": 0}
        odds, p = stats.fisher_exact(tab)
        return {"named_assessable": tab[0][0] + tab[0][1], "named_support_rate": round(tab[0][0] / (tab[0][0] + tab[0][1]), 3),
                "other_support_rate": round(tab[1][0] / (tab[1][0] + tab[1][1]), 3),
                "odds_ratio": round(float(odds), 2) if np.isfinite(odds) else None, "p": float(p)}
    b3 = {tool: {"X": confirm(tool, "replication_species"), "G": confirm(tool, "gene_level")}
          for tool in ("melonnpan", "mimosa2")}

    # B4
    b4 = [{"species": s, "metabolite": m, "melonnpan": (s, m) in mel, "mimosa2": (s, m) in mim,
           "melonnpan_weight": float(w.at[s, m]) if s in w.index and m in w.columns else None}
          for s, m in CONTROLS]

    out = {"contract": "CONTRACTS 5d-vii", "B1_prediction": b1, "B2_shortlists": b2,
           "B3_independent_confirmation": b3, "B4_positive_controls": b4}
    (OUT / "benchmark_summary.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
