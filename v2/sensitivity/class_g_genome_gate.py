"""Sensitivity (Phase 1 audit, 2026-11-30): gate class G on GENOME-level ubiquity too.

Class G's base rate is the share of the 216 uniquely matched species whose HUMAnN reads
meet the threshold. HUMAnN assigns reads of conserved genes partly to `unclassified`, and
the curated a-priori route covers only part of each EC set, so read fractions can sit far
below how widespread an enzyme is in genomes (Phe aminopeptidase 3.4.11.2 is in 1,438 of
1,439 AGORA2 models; its read base rate is 0.079). Here a target's G call is also gated
when its AGORA2 genome-level ubiquity among the uniquely matched species exceeds 0.2
(from agora2_producing_ecs.py, fixed ec-code parser). Tiers are recomputed with the
unchanged evidence_tools.attach_class_evidence; nothing is written in place.
Run after agora2_producing_ecs.py.
"""
from __future__ import annotations
import sys
from pathlib import Path
import pandas as pd
HERE = Path(__file__).resolve().parent
V2 = HERE.parent
sys.path.insert(0, str(V2))
import utils, evidence_tools as et  # noqa: E402,E401
RUN = Path("D:/KI Research-dardel/20261112T100147Z_fb7bf68/Results/tables")


def main() -> None:
    ub = pd.read_csv(HERE / "out" / "agora2_target_ubiquity.tsv", sep="\t")
    gated = set(ub.loc[ub["genome_ubiquity_unique_species"] > utils.EVIDENCE_MAX_BASE_RATE, "kegg"])
    g = pd.read_csv(V2 / "genes" / "out" / "class_g.tsv", sep="\t")
    g2 = g.copy()
    g2.loc[g2["kegg"].isin(gated), "Source_gene_level_support"] = False
    pairs = pd.read_csv(RUN / "final_evidence_synthesis_metabolome_v2.csv", low_memory=False)
    reg = pd.read_csv(V2 / "targets" / "out" / "target_registry.tsv", sep="\t")
    cx = pd.read_csv(V2 / "replication" / "out" / "erawijantari_species_replication.tsv", sep="\t")
    cm = pd.read_csv(V2 / "micom" / "out" / "batch" / "class_m.tsv", sep="\t")
    res = {}
    for name, gg in (("as_run", g), ("genome_gate", g2)):
        t = et.attach_class_evidence(pairs, reg, gg, cx, cm)
        t = t[t["Target_label"] != "not_a_target"].copy()
        t["tier"] = t["Tier_class"].str.split(" (", regex=False).str[0]
        res[name] = t
    a, b = res["as_run"], res["genome_gate"]
    print("G-gated targets (genome ubiquity > 0.2):", len(gated))
    for name, t in res.items():
        sup = t[t["tier"].isin(["Supported", "Conclusive"])]
        print(f"{name}: Supported+ {len(sup)} (stage {int((sup.Target_label == 'stage_associated').sum())}),"
              f" Conclusive {int((t.tier == 'Conclusive').sum())}, G-supported pairs {int(t.Source_gene_level_support.sum())}")
    ch = a[["Species", "Metabolite", "Tier_class"]].merge(
        b[["Species", "Metabolite", "Tier_class"]], on=["Species", "Metabolite"], suffixes=("_as_run", "_genome_gate"))
    ch = ch[ch["Tier_class_as_run"] != ch["Tier_class_genome_gate"]]
    ch.to_csv(HERE / "out" / "class_g_genome_gate_changes.tsv", sep="\t", index=False)
    print(ch.to_string(index=False))


if __name__ == "__main__":
    main()
