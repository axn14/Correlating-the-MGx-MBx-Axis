"""CONTRACTS 5d-vii(3): MIMOSA2 per-model reaction networks, written from AGORA2.

MIMOSA2's manualAGORA mode reads <data_prefix>/AGORA/RxnNetworks/<model>_rxns.txt, an edge
list with columns Species, KO (reaction id), Reac, Prod, stoichReac, stoichProd,
normalized_copy_number (1: shotgun abundances need no 16S copy correction), Rev, LB, UB.
MIMOSA2 ships these only for the original AGORA; this writes them from the AGORA2 JSON
reconstructions the rest of the analysis uses.

Rules (fixed in 5d-vii before running):
- one edge per (product, reactant) pair of every reaction; exchange (EX_), demand (DM_) and
  sink (sink_) reactions excluded;
- metabolite named <KEGG id>[<compartment>] where the AGORA2 metabolite carries a KEGG
  annotation, otherwise its AGORA id, so MIMOSA2 can match the metabolite table by KEGG id;
- Rev = 1 where lb < 0 < ub; a reaction that can only run in reverse (ub <= 0 < -lb) is
  written in the direction it can run. Reversible repeats Rev: MIMOSA2's scoring keeps only
  Reversible == 0 edges, as it does for its own networks.
- Memory (PATCHES.md): only edges with a target compound (any compartment) as reactant or
  product are written. MIMOSA2 scores a compound from the edges in which it appears, so the
  scores of the targets are unchanged; the full networks (2.6 M edges) exceeded the job's memory.

Run:  python v2/benchmark/mimosa2_networks.py
Out:  v2/benchmark/inputs/AGORA/RxnNetworks/<model>_rxns.txt (one per cohort model)
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
V2 = HERE.parent
OUT = HERE / "inputs" / "AGORA" / "RxnNetworks"
MAP = V2 / "micom" / "out" / "cohort_species_agora2.tsv"
SKIP = ("EX_", "DM_", "sink_")


def model_dir() -> Path:
    return next((V2.parent / "Data" / "micom" / "agora2_extracted").glob("*/data"))


def met_name(met: dict) -> str:
    kegg = str(met.get("annotation", {}).get("kegg.compound", "NaN")).split(";")[0].strip()
    comp = met.get("compartment") or met["id"].rsplit("[", 1)[-1].rstrip("]")
    return f"{kegg}[{comp}]" if kegg not in ("", "NaN", "nan") else met["id"]


def edges(model: dict, model_id: str, targets: set | None = None) -> pd.DataFrame:
    names = {m["id"]: met_name(m) for m in model["metabolites"]}
    rows = []
    for r in model["reactions"]:
        if r["id"].startswith(SKIP):
            continue
        lb, ub = float(r["lower_bound"]), float(r["upper_bound"])
        if ub <= 0 < -lb:                       # runs only in reverse: flip it
            coefs = {k: -v for k, v in r["metabolites"].items()}
            lb, ub = -ub, -lb
        else:
            coefs = r["metabolites"]
        reac = [(names[k], -v) for k, v in coefs.items() if v < 0]
        prod = [(names[k], v) for k, v in coefs.items() if v > 0]
        rev = int(lb < 0 < ub)
        for p, sp in prod:
            for q, sq in reac:
                if targets is None or p.split("[")[0] in targets or q.split("[")[0] in targets:
                    rows.append((model_id, r["id"], q, p, sq, sp, 1.0, rev, rev, lb, ub))
    # normalized_copy_number converts 16S counts to per-cell abundance in MIMOSA2's own
    # AGORA files; shotgun abundances are already per species, so it is 1 (as MIMOSA2 itself
    # sets for its gene-profile route).
    return pd.DataFrame(rows, columns=["Species", "KO", "Reac", "Prod", "stoichReac",
                                       "stoichProd", "normalized_copy_number", "Rev", "Reversible",
                                       "LB", "UB"])


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    mp = pd.read_csv(MAP, sep="\t")
    mp = mp[mp["in_agora2"]]
    mdir = model_dir()
    reg = pd.read_csv(V2 / "targets" / "out" / "target_registry.tsv", sep="\t")
    targets = set(reg["kegg"].dropna())
    for old in OUT.glob("*_rxns.txt"):
        old.unlink()
    n_edges = 0
    for path in sorted(set(mp["path"])):
        fname = path.replace("\\", "/").split("/")[-1]
        model_id = fname[:-5]
        e = edges(json.loads((mdir / fname).read_text()), model_id, targets)
        e.to_csv(OUT / f"{model_id}_rxns.txt", sep="\t", index=False)
        n_edges += len(e)
    print(f"{mp['path'].nunique()} models, {n_edges:,} edges -> {OUT}")


if __name__ == "__main__":
    main()
