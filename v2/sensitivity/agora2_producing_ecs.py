"""Sensitivity (Phase 1 audit, 2026-11-30): producing ECs per target from AGORA2, with the
ec-code parser fixed, for ALL 45 registry targets with a KEGG id (a-priori controls too).

Audit finding: genes/stage_enzymes.py:ecs_of() does str() on the `ec-code` annotation and
splits on ;/,/whitespace. AGORA2 stores multi-EC annotations as JSON lists, so
str(['2.6.1.42', '2.6.1.6']) yields tokens like "['2.6.1.42'," that never match the
full-EC regex, and every multi-EC reaction (e.g. VALTA, LEUTA: branched-chain
aminotransferase) was dropped. utils.build_agora2_ec_index already uses a regex findall
for exactly this reason (utils.py:3074-3077). This script applies the same rule to both
target groups, and does not modify stage_enzymes.tsv or any class-G output.

Same production rule as stage_enzymes.py (CONTRACTS 5d-v): a reaction with a complete EC
can NET-PRODUCE the target in an allowed direction; exchange/demand/sink and transport
excluded.

Outputs (v2/sensitivity/out/):
  agora2_producing_ecs.tsv      kegg, target, label, ec, n_models, in_current_route
  agora2_target_ubiquity.tsv    per target: ECs current vs fixed, genome-level ubiquity
                                (share of the 1,439 species models carrying any producing
                                EC), also among the 216 uniquely matched class-G species
                                and among the 48 of them in the analysed 500
Run: .venv/Scripts/python.exe v2/sensitivity/agora2_producing_ecs.py
"""
from __future__ import annotations

import json
import re
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
V2 = HERE.parent
sys.path.insert(0, str(V2)); sys.path.insert(0, str(V2 / "genes"))
import compositional as comp  # noqa: E402  (EC_PRODUCTS: the curated a-priori route)
import stage_enzymes as se    # noqa: E402

EC_RE = re.compile(r"\b\d+\.\d+\.\d+\.\d+\b")
RUN = Path("D:/KI Research-dardel/20261112T100147Z_fb7bf68/Results/tables")


def ecs_fixed(reaction: dict) -> set[str]:
    return set(EC_RE.findall(str(reaction.get("annotation", {}).get("ec-code", ""))))


def main() -> None:
    reg = pd.read_csv(V2 / "targets" / "out" / "target_registry.tsv", sep="\t", dtype=str)
    reg = reg[reg["kegg"].notna()]
    targets = dict(zip(reg["kegg"], reg["short_name"]))
    label = dict(zip(reg["kegg"], reg["label"]))
    keggs = set(targets)
    cur_stage = pd.read_csv(V2 / "genes" / "stage_enzymes.tsv", sep="\t", dtype=str)
    current = defaultdict(set)
    for k, ec in zip(cur_stage["kegg"], cur_stage["ec"]):
        current[k].add(ec)
    for ec, ks in comp.EC_PRODUCTS.items():
        for k in ks:
            current[k].add(ec)

    d = se.model_dir()
    man = pd.read_csv(d / "manifest.csv")
    sp_of = dict(zip(man["file"].str.replace(".json", "", regex=False),
                     man["species"].str.replace("^s__", "", regex=True)))
    paths = sorted(d.glob("*.json"))
    models_by = defaultdict(set)          # (kegg, ec) -> models
    old_by = defaultdict(set)             # same rule with the current (broken) parser
    for i, p in enumerate(paths, 1):
        m = json.loads(p.read_text(encoding="utf-8"))
        by_base: dict[str, set[str]] = {}
        for met in m["metabolites"]:
            raw = str(met.get("annotation", {}).get("kegg.compound", "NaN"))
            ks = {x.strip() for x in raw.split(";")} & keggs
            if ks:
                by_base.setdefault(met["id"].split("[")[0], set()).update(ks)
        if not by_base:
            continue
        for r in m["reactions"]:
            mets = r["metabolites"]
            if len(mets) < 2 or r["id"].startswith(("EX_", "DM_", "sink_")):
                continue
            new, old = ecs_fixed(r), se.ecs_of(r)
            if not new:
                continue
            lb, ub = float(r.get("lower_bound", 0)), float(r.get("upper_bound", 0))
            net, sides = defaultdict(float), defaultdict(set)
            for mid, coef in mets.items():
                for k in by_base.get(mid.split("[")[0], ()):
                    net[k] += coef
                    sides[k].add(1 if coef > 0 else -1)
            for k, c in net.items():
                if len(sides[k]) > 1:
                    continue
                if (c > 0 and ub > 0) or (c < 0 and lb < 0):
                    for ec in new:
                        models_by[(k, ec)].add(p.stem)
                    for ec in old:
                        old_by[(k, ec)].add(p.stem)
        if i % 200 == 0:
            print(f"  {i}/{len(paths)} models", flush=True)

    rows = [{"kegg": k, "target": targets[k], "label": label[k], "ec": ec,
             "n_models": len(v), "n_models_old_parser": len(old_by.get((k, ec), ())),
             "in_current_route": ec in current[k]} for (k, ec), v in models_by.items()]
    ec_df = pd.DataFrame(rows).sort_values(["label", "target", "n_models", "ec"],
                                           ascending=[True, True, False, True])
    ec_df.to_csv(HERE / "out" / "agora2_producing_ecs.tsv", sep="\t", index=False)

    g = pd.read_csv(V2 / "genes" / "out" / "class_g.tsv", sep="\t").drop_duplicates("Species")
    uniq = set(g.loc[g["match_type"] == "unique", "Species"])
    s500 = set(pd.read_csv(RUN / "YACHIDA-CRC-2019_metabolome_partial_correlations_v2.csv",
                           usecols=["Species"])["Species"])
    n_models = len(paths)
    out = []
    for k in sorted(keggs):
        carriers = set().union(*[v for (kk, _), v in models_by.items() if kk == k]) \
            if any(kk == k for kk, _ in models_by) else set()
        sp_car = {sp_of.get(c) for c in carriers}
        sp_uniq = {sp_of.get(f) for f in sp_of if sp_of.get(f) in uniq}
        sp_u500 = sp_uniq & s500
        cur_ecs = sorted(current.get(k, set()))
        fixed_ecs = sorted({ec for (kk, ec) in models_by if kk == k})
        out.append({"kegg": k, "target": targets[k], "label": label[k],
                    "ecs_current_route": ";".join(cur_ecs),
                    "n_ecs_fixed_parser": len(fixed_ecs),
                    "ecs_added_by_fix": ";".join(e for e in fixed_ecs if e not in cur_ecs),
                    "genome_ubiquity_all_models": round(len(carriers) / n_models, 4),
                    "unique_species_with_model": len(sp_uniq),
                    "genome_ubiquity_unique_species": round(len(sp_car & sp_uniq) / len(sp_uniq), 4)
                    if sp_uniq else None,
                    "analysed500_unique_with_model": len(sp_u500),
                    "genome_ubiquity_analysed500_unique": round(len(sp_car & sp_u500) / len(sp_u500), 4)
                    if sp_u500 else None})
    pd.DataFrame(out).to_csv(HERE / "out" / "agora2_target_ubiquity.tsv", sep="\t", index=False)
    print(pd.DataFrame(out).drop(columns=["ecs_current_route", "ecs_added_by_fix"]).to_string(index=False))


if __name__ == "__main__":
    main()
