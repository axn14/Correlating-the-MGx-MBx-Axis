"""Sensitivity (post hoc; written 2026-12-20 to back a number first computed ad hoc on
2026-12-01): the class-G base-rate denominator.

As run (genes/compositional.py, CONTRACTS 5d-v item 2), a target's class-G base rate is the
share of ALL 216 uniquely matched GTDB/HUMAnN species whose stratified HUMAnN reads meet the
read threshold (`gene_level_raw_support`); a call counts toward a tier only where that rate is
<= utils.EVIDENCE_MAX_BASE_RATE (0.2). Most of the 216 are not among the 500 species analysed
(the species in the run's partial-correlation table). This script recomputes the base rate
over the uniquely matched species that ARE among the 500, re-applies the same 0.2 gate, and
re-tiers every target pair with the unchanged evidence_tools.class_tier.

POST HOC. Not pre-declared; the as-run tiers are unchanged and nothing is written in place.

Two readings of "recompute the base rate over the 48" are reported, and must agree:
- "regate_all" (the 1 Dec 2026 ad hoc computation, and the Methods wording): for every
  target, G support = raw support AND base rate over the analysed unique species <= 0.2.
  This can also ADD G support to a target whose 216-species rate is > 0.2 and whose
  analysed-species rate is <= 0.2 (the script reports whether any such target exists).
- "newly_gated_off" (writeup/v3/verify_numbers.py's check): G support is set False for
  targets newly above 0.2 and left as run otherwise.
The script also re-derives "regate_all" through evidence_tools.attach_class_evidence with a
rewritten class_g table (the class_g_genome_gate.py route) and asserts it is identical.

Identity checks before anything is reported (the script raises if any fails):
- the 216-species base rates recomputed here equal class_g.tsv's gene_level_base_rate,
  and raw AND (rate <= 0.2) equals class_g.tsv's Source_gene_level_support;
- class_tier on the run's own rows reproduces the run's Tier_class (4,293 target pairs,
  82 Supported or better, 7 of them CRC-associated, 1 Conclusive);
- the run's per-pair Source_gene_level_support equals the class_g.tsv join.

Inputs
  v2/genes/out/class_g.tsv
  RUN/YACHIDA-CRC-2019_metabolome_partial_correlations_v2.csv   (the 500 analysed species)
  RUN/final_evidence_classes_v2.csv                             (as-run tiers)
  RUN/final_evidence_synthesis_metabolome_v2.csv, v2/targets/out/target_registry.tsv,
  v2/replication/out/erawijantari_species_replication.tsv,
  v2/micom/out/batch/class_m.tsv                                (attach_class_evidence route)
Outputs (v2/sensitivity/out/)
  class_g_denominator_summary.tsv     one row per rule: tier counts, gated targets
  class_g_denominator_changes.tsv     every target pair whose tier changes, per rule
  class_g_denominator_base_rates.tsv  per-target base rate over 216 and over the analysed set
  class_g_denominator.log             this script's stdout (written by the script)

Run:  .venv/Scripts/python.exe -X utf8 v2/sensitivity/class_g_denominator.py
"""
from __future__ import annotations

import io
import sys
from contextlib import redirect_stdout
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
V2 = HERE.parent
sys.path.insert(0, str(V2))
import evidence_tools as et  # noqa: E402
import utils  # noqa: E402

RUN = Path("D:/KI Research-dardel/20261112T100147Z_fb7bf68/Results/tables")
OUT = HERE / "out"
GATE = utils.EVIDENCE_MAX_BASE_RATE
SUP_PLUS = ("Supported", "Conclusive")


def tier(df: pd.DataFrame) -> pd.Series:
    return df.apply(et.class_tier, axis=1)


def short(s: pd.Series) -> pd.Series:
    return s.str.split(" (", regex=False).str[0]


def summarise(rule: str, t: pd.DataFrame, tc: pd.Series, gated: list[str]) -> dict:
    ts = short(tc)
    sup = ts.isin(SUP_PLUS)
    crc = t["Target_label"] == "stage_associated"
    return {"rule": rule,
            "targets_G_gated": ";".join(gated), "n_targets_G_gated": len(gated),
            "pairs": len(t),
            "G_supported_pairs": int(t["Source_gene_level_support"].astype(bool).sum()),
            "Supported_plus": int(sup.sum()),
            "Supported_plus_CRC_associated": int((sup & crc).sum()),
            "Conclusive": int((ts == "Conclusive").sum()),
            "Supported": int((ts == "Supported").sum()),
            "Single_class": int((ts == "Single-class").sum()),
            "Observational_only": int((ts == "Observational only").sum()),
            "Unsupported": int((ts == "Unsupported").sum()),
            "Conclusive_pairs": "; ".join(f"{a} -> {b}" for a, b in
                                          t.loc[ts == "Conclusive", ["Species", "Metabolite"]].values)}


def run() -> None:
    assert GATE == 0.2, GATE
    g = pd.read_csv(V2 / "genes" / "out" / "class_g.tsv", sep="\t")
    s500 = set(pd.read_csv(RUN / "YACHIDA-CRC-2019_metabolome_partial_correlations_v2.csv",
                           usecols=["Species"])["Species"])
    assert len(s500) == 500, len(s500)
    gu = g[g["match_type"] == "unique"]
    n216 = gu["Species"].nunique()
    gu_a = gu[gu["Species"].isin(s500)]
    n_a = gu_a["Species"].nunique()
    assert n216 == 216, n216
    br216 = gu.groupby("kegg")["gene_level_raw_support"].mean()
    br_a = gu_a.groupby("kegg")["gene_level_raw_support"].mean()
    assert set(br_a.index) == set(br216.index), "a target has no row among the analysed species"

    # identity 1: class_g.tsv's base rate and gate
    assert (g["kegg"].map(br216) - g["gene_level_base_rate"]).abs().max() < 1e-12, "216 base rate"
    assert ((g["gene_level_raw_support"] & (g["gene_level_base_rate"] <= GATE))
            == g["Source_gene_level_support"]).all(), "class_g gate"

    gated216 = sorted(br216[br216 > GATE].index)
    gated_a = sorted(br_a[br_a > GATE].index)
    newly = sorted(set(gated_a) - set(gated216))
    ungated = sorted(set(gated216) - set(gated_a))

    # identity 2: the run's tiers
    d = pd.read_csv(RUN / "final_evidence_classes_v2.csv", low_memory=False)
    t = d[d["Target_label"] != "not_a_target"].copy().reset_index(drop=True)
    tc0 = tier(t)
    assert (tc0 == t["Tier_class"]).all(), "class_tier does not reproduce the run's Tier_class"
    s0 = summarise("as_run_216", t, tc0, gated216)
    assert (s0["pairs"], s0["Supported_plus"], s0["Supported_plus_CRC_associated"], s0["Conclusive"]) \
        == (4293, 82, 7, 1), s0

    # identity 3: the run's per-pair G support equals the class_g.tsv join
    raw = g.set_index(["Species", "kegg"])["gene_level_raw_support"]
    t["g_raw"] = [bool(raw.get((s, k), False)) for s, k in zip(t["Species"], t["KEGG"])]
    gav = t["Source_gene_level_available"].astype(bool)
    assert ((t["g_raw"] & gav & (t["KEGG"].map(br216) <= GATE))
            == (t["Source_gene_level_support"].astype(bool) & gav)).all(), "run G support != class_g join"

    # rule A: regate every target on the analysed-species rate (1 Dec computation)
    ta = t.copy()
    ta["Source_gene_level_support"] = ta["g_raw"] & (ta["KEGG"].map(br_a) <= GATE)
    tca = tier(ta)
    # rule B: only the newly gated targets lose G (verify_numbers.py check)
    tb = t.copy()
    tb.loc[tb["KEGG"].isin(newly), "Source_gene_level_support"] = False
    tcb = tier(tb)
    # rule A via attach_class_evidence with a rewritten class_g (class_g_genome_gate.py route)
    g2 = g.copy()
    g2["gene_level_base_rate"] = g2["kegg"].map(br_a)
    g2["Source_gene_level_support"] = g2["gene_level_raw_support"] & (g2["gene_level_base_rate"] <= GATE)
    pairs = pd.read_csv(RUN / "final_evidence_synthesis_metabolome_v2.csv", low_memory=False)
    reg = pd.read_csv(V2 / "targets" / "out" / "target_registry.tsv", sep="\t")
    cx = pd.read_csv(V2 / "replication" / "out" / "erawijantari_species_replication.tsv", sep="\t")
    cm = pd.read_csv(V2 / "micom" / "out" / "batch" / "class_m.tsv", sep="\t")
    chk = et.attach_class_evidence(pairs, reg, g, cx, cm)
    chk = chk[chk["Target_label"] != "not_a_target"].reset_index(drop=True)
    assert (chk[["Species", "Metabolite", "Tier_class"]].values
            == t[["Species", "Metabolite", "Tier_class"]].values).all(), "attach route != run"
    tc_route = et.attach_class_evidence(pairs, reg, g2, cx, cm)
    tc_route = tc_route[tc_route["Target_label"] != "not_a_target"].reset_index(drop=True)
    assert (tc_route[["Species", "Metabolite"]].values == t[["Species", "Metabolite"]].values).all()
    assert (tc_route["Tier_class"].values == tca.values).all(), "attach route != regate_all"
    assert (tca == tcb).all(), "regate_all and newly_gated_off disagree"

    sa = summarise("analysed_regate_all", ta, tca, gated_a)
    sb = summarise("analysed_newly_gated_off", tb, tcb, gated_a)
    summ = pd.DataFrame([s0, sa, sb])
    summ.insert(1, "n_unique_species", [n216, n_a, n_a])
    summ["targets_newly_gated"] = ["", ";".join(newly), ";".join(newly)]
    summ["targets_newly_ungated"] = ["", ";".join(ungated), ";".join(ungated)]
    summ.to_csv(OUT / "class_g_denominator_summary.tsv", sep="\t", index=False)

    names = (reg.assign(kegg=reg["target"].str.split("_").str[0])
             .set_index("kegg")[["target", "label"]])
    brt = pd.DataFrame({"base_rate_216": br216, f"base_rate_analysed_{n_a}": br_a})
    brt["ratio"] = brt.iloc[:, 1] / brt.iloc[:, 0]
    brt["gated_216"] = brt["base_rate_216"] > GATE
    brt[f"gated_analysed_{n_a}"] = brt.iloc[:, 1] > GATE
    brt = names.join(brt, how="right")
    brt.index.name = "kegg"
    brt.round(4).to_csv(OUT / "class_g_denominator_base_rates.tsv", sep="\t")

    rows = []
    for rule, tc in (("analysed_regate_all", tca), ("analysed_newly_gated_off", tcb)):
        m = tc != tc0
        c = t.loc[m, ["Species", "Metabolite", "Target_label", "Classes_supporting"]].copy()
        c.insert(0, "rule", rule)
        c["Tier_class_as_run"] = tc0[m].values
        c["Tier_class_analysed"] = tc[m].values
        c["fell_from_Supported_plus"] = short(c["Tier_class_as_run"]).isin(SUP_PLUS) \
            & ~short(c["Tier_class_analysed"]).isin(SUP_PLUS)
        rows.append(c)
    ch = pd.concat(rows, ignore_index=True)
    ch.to_csv(OUT / "class_g_denominator_changes.tsv", sep="\t", index=False)

    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 40)
    print(f"Unique matched species: {n216}; of them among the {len(s500)} analysed: {n_a}")
    print(f"Gate: base rate <= {GATE}")
    print("Targets gated over 216:", gated216)
    print(f"Targets gated over {n_a}:", gated_a)
    print("Newly gated:", newly, "| newly ungated:", ungated)
    print("\nPer-target base rates (gated or with any raw support):")
    show = brt[(brt["base_rate_216"] > 0) | brt.iloc[:, 3]]
    print(show.round(3).to_string())
    print("\nSummary:")
    print(summ.drop(columns=["Conclusive_pairs"]).T.to_string())
    print("\nConclusive pair(s):", "; ".join(summ["Conclusive_pairs"].unique()))
    print("\nTier changes (both rules identical; asserted):")
    print(ch[ch["rule"] == "analysed_regate_all"].drop(columns="rule").to_string(index=False))
    fell = ch[(ch["rule"] == "analysed_regate_all") & ch["fell_from_Supported_plus"]]
    print(f"\nFell from Supported+: {len(fell)}; CRC-associated among them: "
          f"{int((fell['Target_label'] == 'stage_associated').sum())}")
    print("Identity checks passed: class_g base rate/gate; run tiers (4293, 82, 7 CRC, 1 Conclusive);"
          " run G support = class_g join; attach_class_evidence route = regate_all = newly_gated_off.")


def main() -> None:
    buf = io.StringIO()

    class Tee(io.TextIOBase):
        def write(self, s):
            sys.__stdout__.write(s)
            buf.write(s)
            return len(s)

    with redirect_stdout(Tee()):
        run()
    (OUT / "class_g_denominator.log").write_text(buf.getvalue(), encoding="utf-8")


if __name__ == "__main__":
    main()
