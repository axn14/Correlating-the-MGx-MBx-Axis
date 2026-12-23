"""Sensitivity (Phase 1 audit, 2026-11-30): class-G read threshold and sample set.

The class-G rule (CONTRACTS 5d; genes/compositional.py:264-272) counts a stratified HUMAnN
row as support when it has reads in >= 10% of ALL 347 Yachida accessions and >= 10 samples.
The 347 include the 70 adenoma (MP) and post-surgery (HS) samples outside the primary set.
This script recomputes class G at fractions 5/10/20% on (a) the 347 (as run) and (b) the
277 primary samples, re-applies the 0.2 base-rate gate, and re-tiers every pair with the
unchanged evidence_tools.attach_class_evidence. It writes no class-G or tier file in place.

Limit: stage-target rows (gf_stage_rows.tsv.gz, Dardel extraction) carry only a 347-sample
count, so for the 17 stage targets with an EC route, setting (b) still uses the 347 count
(flagged `stage_rows_on_347 = True`). An exact 277 sweep needs per-sample stage rows.

The first setting (347, 10%) must reproduce class_g.tsv and the run's tiers exactly; the
script raises if it does not.
Run: .venv/Scripts/python.exe v2/sensitivity/class_g_sweep.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
V2 = HERE.parent
sys.path.insert(0, str(V2)); sys.path.insert(0, str(V2 / "genes"))
import utils                    # noqa: E402
import evidence_tools as et     # noqa: E402
import compositional as comp    # noqa: E402
import progression_axis as pa   # noqa: E402

RUN = Path("D:/KI Research-dardel/20261112T100147Z_fb7bf68/Results/tables")
PRIMARY = ("Healthy", "Early_CRC", "Advanced_CRC")


def class_g(spw, rows, samples, frac, stage, base):
    prev = (spw.reindex(samples, fill_value=0) > 0).sum(axis=0)
    need = max(comp.G_MIN_SAMPLES, frac * len(samples))
    ecs_of = comp.cluster_ecs()
    support: dict[tuple[str, str], bool] = {}
    for r in rows:
        u, s = r.split("|", 1)
        if prev.get(r, 0) < need:
            continue
        for ec in ecs_of.get(u, ()):
            for k in comp.EC_PRODUCTS.get(ec, ()):
                support[(comp.norm_humann(s), k)] = True
    stage_need = max(comp.G_MIN_SAMPLES, frac * 347)          # 347-count only (see Limit)
    for s, k, n in stage:
        if n >= stage_need:
            support[(comp.norm_humann(s), k)] = True
    g = base.copy()
    uniq = g["match_type"] == "unique"
    g["gene_level_raw_support"] = [bool(u_) and support.get((comp.norm_gtdb(sp), k), False)
                                   for u_, sp, k in zip(uniq, g["Species"], g["kegg"])]
    br = g[uniq].groupby("kegg")["gene_level_raw_support"].mean()
    g["gene_level_base_rate"] = g["kegg"].map(br)
    g["Source_gene_level_support"] = g["gene_level_raw_support"] & (
        g["gene_level_base_rate"] <= utils.EVIDENCE_MAX_BASE_RATE)
    return g, br


def tiers(g, pairs, reg, cx, cm):
    out = et.attach_class_evidence(pairs, reg, g, cx, cm)
    t = out[out["Target_label"] != "not_a_target"].copy()
    t["tier"] = t["Tier_class"].str.split(" (", regex=False).str[0]
    return t


def main() -> None:
    cw = pa.load_crosswalk()
    acc = cw["Accession"].tolist()
    prim = cw.loc[cw["Stage.Group"].isin(PRIMARY), "Accession"].tolist()
    assert len(acc) == 347 and len(prim) == 277, (len(acc), len(prim))
    _, spw, sp_long, _ = pa.load_long(pa.LONG, acc)
    rows = sorted(sp_long["row"].unique())
    se = pd.read_csv(comp.STAGE_ENZ, sep="\t", dtype=str)
    ec_to_k = se.groupby("ec")["kegg"].apply(set).to_dict()
    scl = pd.read_csv(comp.STAGE_CLUSTERS, sep="\t", dtype=str)
    sec = scl.groupby("uniref90")["ec"].apply(set).to_dict()
    sr = pd.read_csv(comp.STAGE_ROWS, sep="\t", dtype={"n_nz_cohort": int})
    stage = [(s, k, n) for u, s, n in zip(sr["uniref90"], sr["species"], sr["n_nz_cohort"])
             for ec in sec.get(u, ()) for k in ec_to_k.get(ec, ())]

    base = pd.read_csv(V2 / "genes" / "out" / "class_g.tsv", sep="\t")
    pairs = pd.read_csv(RUN / "final_evidence_synthesis_metabolome_v2.csv", low_memory=False)
    reg = pd.read_csv(V2 / "targets" / "out" / "target_registry.tsv", sep="\t")
    cx = pd.read_csv(V2 / "replication" / "out" / "erawijantari_species_replication.tsv", sep="\t")
    cm = pd.read_csv(V2 / "micom" / "out" / "batch" / "class_m.tsv", sep="\t")
    run_t = pd.read_csv(RUN / "final_evidence_classes_v2.csv", low_memory=False)
    run_t = run_t[run_t["Target_label"] != "not_a_target"]

    summary, brs = [], {}
    for setting, samples in (("347_as_run", acc), ("277_primary", prim)):
        for frac in (0.05, 0.10, 0.20):
            g, br = class_g(spw, rows, samples, frac, stage, base)
            if setting == "347_as_run" and frac == 0.10:
                same = (g["gene_level_raw_support"].values == base["gene_level_raw_support"].values).all() \
                    and (g["Source_gene_level_support"].values == base["Source_gene_level_support"].values).all()
                if not same:
                    raise SystemExit("baseline (347, 10%) does not reproduce class_g.tsv")
            t = tiers(g, pairs, reg, cx, cm)
            if setting == "347_as_run" and frac == 0.10:
                if not (t["Tier_class"].values == run_t["Tier_class"].values).all():
                    raise SystemExit("baseline does not reproduce the run's tiers")
            sup = t[t["tier"].isin(["Supported", "Conclusive"])]
            summary.append({
                "samples": setting, "fraction": frac,
                "min_samples": max(comp.G_MIN_SAMPLES, frac * len(samples)),
                "stage_rows_on_347": setting != "347_as_run",
                "G_raw_support_pairs": int(g["gene_level_raw_support"].sum()),
                "G_support_after_gate": int(g["Source_gene_level_support"].sum()),
                "targets_gated_out": ";".join(sorted(br[br > utils.EVIDENCE_MAX_BASE_RATE].index)),
                "pairs_G_supported_in_pool": int(t["Source_gene_level_support"].sum()),
                "Supported_plus": len(sup),
                "Supported_plus_stage": int((sup["Target_label"] == "stage_associated").sum()),
                "Conclusive": int((t["tier"] == "Conclusive").sum()),
                "Conclusive_pairs": "; ".join(f"{a} -> {b}" for a, b in
                                              t.loc[t["tier"] == "Conclusive", ["Species", "Metabolite"]].values),
                "stage_supported_pairs": "; ".join(
                    f"{a} -> {b} [{c}]" for a, b, c in
                    sup.loc[sup["Target_label"] == "stage_associated",
                            ["Species", "Metabolite", "Classes_supporting"]].values)})
            brs[f"{setting}_{int(frac * 100)}"] = br
    s = pd.DataFrame(summary)
    s.to_csv(HERE / "out" / "class_g_sweep.tsv", sep="\t", index=False)
    pd.DataFrame(brs).round(4).to_csv(HERE / "out" / "class_g_sweep_base_rates.tsv", sep="\t")
    pd.set_option("display.width", 250)
    print(s.drop(columns=["stage_supported_pairs", "Conclusive_pairs"]).to_string(index=False))
    print(pd.DataFrame(brs).round(3).to_string())


if __name__ == "__main__":
    main()
