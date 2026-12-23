"""Sensitivity (Phase 1 audit, 2026-11-30): MICOM certification bias and the 5%-gap run.

1. The 277 primary samples: which failed, and do the 137 certified (gap <= 1%) differ from
   the 139 solved-but-uncertified in stage group (chi-square), species richness and
   sequencing depth (Mann-Whitney)? Richness is counted twice: species > 0 in the full
   Yachida table, and taxa entering the community model (taxonomy.tsv).
2. Tiers with class M taken from the pre-declared 5%-gap columns (sens5pct_*) of
   class_m.tsv instead of the 1% columns, via the unchanged attach_class_evidence.
Writes v2/sensitivity/out/micom_certification.tsv and prints the tests.
"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import chi2_contingency, mannwhitneyu
HERE = Path(__file__).resolve().parent
V2 = HERE.parent
sys.path.insert(0, str(V2))
import utils, evidence_tools as et  # noqa: E402,E401
RUN = Path("D:/KI Research-dardel/20261112T100147Z_fb7bf68/Results/tables")
B = V2 / "micom" / "out" / "batch"


def main() -> None:
    st = pd.read_csv(B / "micom_solve_status_v2.tsv", sep="\t", dtype={"sample_id": str})
    meta = pd.read_csv(utils.DATA_DIR / "YACHIDA-CRC-2019 metadata.tsv", sep="\t", dtype={"Sample": str})
    meta["grp"] = meta["Study.Group"].map(utils.STAGE_GROUP_MAP) if hasattr(utils, "STAGE_GROUP_MAP") else meta["Study.Group"]
    sp = pd.read_csv(utils.DATA_DIR / "YACHIDA-CRC-2019 species.tsv", sep="\t", dtype={"Sample": str}).set_index("Sample")
    rich = (sp > 0).sum(axis=1).rename("richness_all_species")
    depth = pd.read_csv(V2 / "targets" / "out" / "sample_depth_proxy.tsv", sep="\t", dtype={"Sample": str}).set_index("Sample")["log10_bytes"]
    tax = pd.read_csv(B / "taxonomy.tsv", sep="\t", dtype=str)
    scol = next(c for c in tax.columns if c.lower() in ("sample_id", "sample"))
    ntax = tax.groupby(scol).size().rename("taxa_in_model")
    d = st.merge(meta[["Sample", "Study.Group", "grp"]], left_on="sample_id", right_on="Sample", how="left")
    d = d.join(rich, on="sample_id").join(depth.rename("log10_depth"), on="sample_id").join(ntax, on="sample_id")
    d["status"] = np.where(~d["ok"].astype(bool), "failed",
                           np.where(d["certified_1pct"].astype(bool), "certified_1pct", "uncertified"))
    d.to_csv(HERE / "out" / "micom_certification.tsv", sep="\t", index=False)
    print(d["status"].value_counts().to_string())
    print("\nfailed:", d.loc[d.status == "failed", ["sample_id", "Study.Group", "taxa_in_model", "error"]].to_string(index=False))
    s = d[d.status != "failed"]
    ct = pd.crosstab(s["grp"], s["status"])
    chi2, p, dof, _ = chi2_contingency(ct)
    print("\nstage group x certification:\n", ct.to_string(), f"\nchi-square {chi2:.2f}, df {dof}, p {p:.3g}")
    for v in ("richness_all_species", "taxa_in_model", "log10_depth", "gap_rel"):
        a = s.loc[s.status == "certified_1pct", v].dropna(); b = s.loc[s.status == "uncertified", v].dropna()
        u, pv = mannwhitneyu(a, b, alternative="two-sided")
        print(f"{v}: certified median {a.median():.3g} (n {len(a)}) vs uncertified {b.median():.3g} (n {len(b)}); MW p {pv:.3g}")
    # 5% sensitivity tiers
    pairs = pd.read_csv(RUN / "final_evidence_synthesis_metabolome_v2.csv", low_memory=False)
    reg = pd.read_csv(V2 / "targets" / "out" / "target_registry.tsv", sep="\t")
    g = pd.read_csv(V2 / "genes" / "out" / "class_g.tsv", sep="\t")
    cx = pd.read_csv(V2 / "replication" / "out" / "erawijantari_species_replication.tsv", sep="\t")
    cm = pd.read_csv(B / "class_m.tsv", sep="\t")
    cm5 = cm.drop(columns=["Source_mechanistic_available", "Source_mechanistic_support"]).rename(
        columns={"sens5pct_available": "Source_mechanistic_available", "sens5pct_support": "Source_mechanistic_support"})
    out = {}
    for name, m in (("1pct", cm), ("5pct", cm5)):
        t = et.attach_class_evidence(pairs, reg, g, cx, m)
        t = t[t["Target_label"] != "not_a_target"].copy()
        t["tier"] = t["Tier_class"].str.split(" (", regex=False).str[0]
        out[name] = t
        sup = t[t.tier.isin(["Supported", "Conclusive"])]
        print(f"\nclass M at {name}: M-available pairs in pool {int(t.Source_mechanistic_available.sum())}, "
              f"M-supported pairs in pool {int(t.Source_mechanistic_support.sum())}, Supported+ {len(sup)}, "
              f"Conclusive {int((t.tier == 'Conclusive').sum())}")
    diff = out["1pct"]["Tier_class"].values != out["5pct"]["Tier_class"].values
    print("pairs whose tier changes at 5%:", int(diff.sum()))
    if diff.any():
        print(out["5pct"].loc[diff, ["Species", "Metabolite", "Tier_class"]].to_string(index=False))


if __name__ == "__main__":
    main()
