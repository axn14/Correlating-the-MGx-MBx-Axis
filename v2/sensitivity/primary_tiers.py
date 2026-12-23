"""Per-pair tiers under the primary rule (owner decision 2026-12-18, CONTRACTS 5d-viii, option B).

The primary rule applies the 0.2 base-rate gate per target to every source: MOFA co-loading
on its per-target call rate and class X on its significance rate (q < 0.05, either sign), in
addition to the R, G and M gating the run already applied. base_rate_gate_uniform.py computes
the counts and the null for this rule (rule "mofa_x") but saves only the Supported-or-better
links. This script saves the tier of EVERY pair under the primary rule, beside its as-run
tier, so the text and the figures can report the tiers below Supported (for example
V. atypica and putrescine) and the best tier per target.

Nothing is redefined. The masking repeats base_rate_gate_uniform.py's "mofa_x" rule line for
line, tiers come from evidence_tools.class_tier, and before writing the script asserts:
- the as-run tiers reproduce the run's Tier_class (identity check);
- the primary Supported-or-better set equals base_rate_gate_uniform_links.tsv rule "mofa_x".
No null is computed here (see base_rate_gate_uniform_summary.tsv).

Run:  .venv/Scripts/python.exe -X utf8 v2/sensitivity/primary_tiers.py
Out:  v2/sensitivity/out/primary_tiers.tsv, primary_tiers_summary.tsv
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
V2 = HERE.parent
sys.path.insert(0, str(V2))
sys.path.insert(0, str(V2 / "calibration"))
import evidence_tools as et  # noqa: E402
import utils  # noqa: E402
import class_null as cn  # noqa: E402

RUN = Path("D:/KI Research-dardel/20261112T100147Z_fb7bf68/Results/tables")
GATE = utils.EVIDENCE_MAX_BASE_RATE
OUT = HERE / "out"
TIERS = ["Conclusive", "Supported", "Single-class", "Observational only", "Unsupported"]


def main() -> None:
    assert GATE == 0.2, GATE
    d = pd.read_csv(RUN / "final_evidence_classes_v2.csv", low_memory=False)
    d = d[d["Target_label"] != "not_a_target"].reset_index(drop=True)
    x = pd.read_csv(cn.XTAB, sep="\t")[["Species", "Metabolite", "Rho_erawijantari", "Q_erawijantari"]]
    d = d.merge(x, on=["Species", "Metabolite"], how="left", validate="one_to_one")
    assert (d.apply(et.class_tier, axis=1) == d["Tier_class"]).all(), "tier rule identity check"

    met = d["Metabolite"].to_numpy()
    xa = d["Source_replication_species_available"].to_numpy(bool)
    xs, xc = cn.x_calls(*(d[c].to_numpy() for c in ("Rho_erawijantari", "Q_erawijantari", "Rho_partial")))
    assert (xs[xa] == d.loc[xa, "Source_replication_species_support"].to_numpy(bool)).all()

    # MOFA per-target call rate, as in base_rate_gate_uniform.py
    mofa_av = d["MOFA_in_factor_model"] == True  # noqa: E712
    mofa_rate = d[mofa_av].groupby("Metabolite")["MOFA_coloading_call"].apply(lambda s: s.eq(True).mean())
    # X significance rate per target over X-available pairs
    sig = pd.Series((xs | xc)[xa], index=met[xa]).groupby(level=0).mean()
    x_gated = set(sig[sig > GATE].index)
    mofa_gated = set(mofa_rate[mofa_rate > GATE].index)

    f = d.copy()
    f.loc[(f.Source_mofa_coloading_support == True)  # noqa: E712
          & f.Metabolite.isin(mofa_gated), "Source_mofa_coloading_support"] = False
    f.loc[f.Metabolite.isin(x_gated), "Source_replication_species_support"] = False
    prim = f.apply(et.class_tier, axis=1)

    out = pd.DataFrame({
        "Species": d.Species, "Metabolite": d.Metabolite, "Target_label": d.Target_label,
        "Tier_as_run": d.Tier_class.str.split(" (", regex=False).str[0], "Tier_class_as_run": d.Tier_class,
        "Tier_primary": prim.str.split(" (", regex=False).str[0], "Tier_class_primary": prim,
        "MOFA_rate_target": d.Metabolite.map(mofa_rate).round(3),
        "X_significance_rate_target": d.Metabolite.map(sig).round(3),
        "MOFA_gated": d.Metabolite.isin(mofa_gated), "X_gated": d.Metabolite.isin(x_gated),
    })

    # the primary Supported-or-better set must equal the null script's "mofa_x" links
    ref = pd.read_csv(OUT / "base_rate_gate_uniform_links.tsv", sep="\t")
    ref = set(map(tuple, ref.loc[ref.rule == "mofa_x", ["Species", "Metabolite"]].to_numpy()))
    mine = set(map(tuple, out.loc[out.Tier_primary.isin(["Supported", "Conclusive"]),
                                  ["Species", "Metabolite"]].to_numpy()))
    assert mine == ref, (mine ^ ref)
    assert len(mine) == 13, len(mine)

    rows = []
    for rule, col in (("as_run", "Tier_as_run"), ("primary", "Tier_primary")):
        for lab in ("all",) + cn.LABELS:
            s = out if lab == "all" else out[out.Target_label == lab]
            for t in TIERS:
                rows.append({"rule": rule, "targets": lab, "tier": t, "n": int((s[col] == t).sum())})
    summ = pd.DataFrame(rows)

    OUT.mkdir(exist_ok=True)
    out.to_csv(OUT / "primary_tiers.tsv", sep="\t", index=False)
    summ.to_csv(OUT / "primary_tiers_summary.tsv", sep="\t", index=False)
    print("MOFA-gated targets:", len(mofa_gated), " X-gated targets:", sorted(x_gated))
    print(summ.pivot_table(index=["targets", "tier"], columns="rule", values="n").to_string())
    va = out[(out.Species.str.contains("Veillonella atypica")) & (out.Metabolite.str.contains("Putrescine"))]
    print(va[["Species", "Metabolite", "Tier_class_as_run", "Tier_class_primary"]].to_string(index=False))


if __name__ == "__main__":
    main()
