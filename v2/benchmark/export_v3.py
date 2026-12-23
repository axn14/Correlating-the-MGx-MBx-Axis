"""CONTRACTS 5d-vii: input tables for the MelonnPan and MIMOSA2 benchmark.

Writes under v2/benchmark/inputs/:
  melonnpan_metag.tsv   samples x the 500 analysed species, relative abundance closed over them
  melonnpan_metab.tsv   samples x the registry targets, PQN-normalised log10 values
  mimosa2_species.tsv   OTU (AGORA2 model id) x samples, relative abundance summed per model
  mimosa2_mets.tsv      compound (<KEGG id>[e]) x samples, the same PQN log10 values
  mimosa2_config.txt    MIMOSA2 configuration (manualAGORA, rankBased)
  export_provenance.json

Samples are the Yachida primary set (n = 277). Metabolites are transformed exactly as in the
pipeline (utils.filter_by_prevalence + utils.transform_metabolites).

Run:  python v2/benchmark/export_v3.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
V2 = HERE.parent
sys.path.insert(0, str(V2))
import utils  # noqa: E402

RUN = Path("D:/KI Research-dardel/20261112T100147Z_fb7bf68/Results/tables")
IN = HERE / "inputs"
PRIMARY = ("Healthy", "Stage_0", "Stage_I_II", "Stage_III_IV")


def main() -> None:
    IN.mkdir(parents=True, exist_ok=True)
    d = utils.DATA_DIR
    meta = pd.read_csv(d / "YACHIDA-CRC-2019 metadata.tsv", sep="\t", dtype={"Sample": str})
    keep = meta.loc[meta["Study.Group"].isin(PRIMARY), "Sample"].tolist()
    sp = pd.read_csv(d / "YACHIDA-CRC-2019 species.tsv", sep="\t", dtype={"Sample": str})
    sp = sp[sp["Sample"].isin(keep)].set_index("Sample")
    short = {c: c.split("s__")[-1] for c in sp.columns}
    sp = sp.rename(columns=short)
    sp = sp.T.groupby(level=0).sum().T                         # GTDB names can repeat across strains

    # the 500 species the pipeline analysed
    da = pd.read_csv(RUN / "differential_abundance_v2.csv")
    s500 = sorted(set(da[(da["Dataset"] == "YACHIDA-CRC-2019") & (da["Assay"] == "species")]["Feature"]))
    assert len(s500) == 500 and set(s500) <= set(sp.columns), "500-species set does not match"
    metag = sp[s500]
    metag = metag.div(metag.sum(axis=1), axis=0).fillna(0)

    mt = pd.read_csv(d / "YACHIDA-CRC-2019 mtb.tsv", sep="\t", dtype={"Sample": str})
    mt = mt[mt["Sample"].isin(keep)].set_index("Sample").loc[metag.index].reset_index()
    mt_t, _ = utils.transform_metabolites(utils.filter_by_prevalence(mt, utils.PREVALENCE_MTB))
    mt_t = mt_t.set_index("Sample").loc[metag.index]
    reg = pd.read_csv(V2 / "targets" / "out" / "target_registry.tsv", sep="\t")
    targets = [t for t in reg["target"] if t in mt_t.columns]
    assert len(targets) == len(reg), f"{len(reg) - len(targets)} targets missing from the metabolome"
    metab = mt_t[targets]

    metag.to_csv(IN / "melonnpan_metag.tsv", sep="\t", index_label="Sample")
    metab.to_csv(IN / "melonnpan_metab.tsv", sep="\t", index_label="Sample")

    # MIMOSA2: species with an AGORA2 model, summed per model, features x samples
    mp = pd.read_csv(V2 / "micom" / "out" / "cohort_species_agora2.tsv", sep="\t")
    mp = mp[mp["in_agora2"]]
    model = {s: p.replace("\\", "/").split("/")[-1][:-5] for s, p in zip(mp["species"], mp["path"])}
    present = [s for s in model if s in sp.columns]
    m2s = sp[present].T
    m2s.index = [model[s] for s in present]
    m2s = m2s.groupby(level=0).sum()
    m2s.insert(0, "OTU", m2s.index)
    m2s.to_csv(IN / "mimosa2_species.tsv", sep="\t", index=False)

    kegg_targets = reg.dropna(subset=["kegg"])
    m2m = metab[kegg_targets["target"]].T
    m2m.index = [f"{k}[e]" for k in kegg_targets["kegg"]]
    m2m.insert(0, "compound", m2m.index)
    m2m.to_csv(IN / "mimosa2_mets.tsv", sep="\t", index=False)

    cfg = [("file1", "inputs/mimosa2_species.tsv"), ("file2", "inputs/mimosa2_mets.tsv"),
           ("file1_type", "Sequence variants (ASVs)"), ("ref_choices", "AGORA genomes and models"),
           ("data_prefix", "inputs/"), ("manualAGORA", "TRUE"), ("rankBased", "TRUE"),
           ("metType", "KEGG Compound IDs"), ("compare_only", "FALSE")]
    (IN / "mimosa2_config.txt").write_text("\n".join(f"{k}\t{v}" for k, v in cfg) + "\n")

    prov = {"script": "v2/benchmark/export_v3.py", "contract": "CONTRACTS 5d-vii",
            "samples": len(metag), "melonnpan_species": metag.shape[1],
            "targets": len(targets), "mimosa2_models": int(len(m2s)),
            "mimosa2_targets_with_kegg": int(len(m2m)),
            "mean_abundance_in_agora2_models": round(float(sp[present].sum(axis=1).mean()), 3)}
    (IN / "export_provenance.json").write_text(json.dumps(prov, indent=1))
    print(json.dumps(prov, indent=1))


if __name__ == "__main__":
    main()
