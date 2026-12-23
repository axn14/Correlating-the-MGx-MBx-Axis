"""Sensitivity (22 Dec 2026): the primary rule plus the genome-level class-G gate, with its null.

class_g_genome_gate.py (30 Nov) withholds class G for a target whose AGORA2 genome-level
ubiquity among the uniquely matched species exceeds 0.2. It was run on the implemented rule
only, and gave counts only. This script applies the same gate on top of the primary rule
(CONTRACTS 5d-viii: the 0.2 gate per target on MOFA and on X's significance rate) and runs the
within-metabolite tier-rule null for both.

Nothing is redefined:
- tiers come from evidence_tools.class_tier through calibration/class_null.py;
- the MOFA and X masks are built as in base_rate_gate_uniform.py;
- the genome-gated KEGG set is read from out/agora2_target_ubiquity.tsv, with the same
  threshold as class_g_genome_gate.py.
The genome gate depends only on AGORA2, never on the cohort, so it is the same in every draw.
Checks before anything is written:
- the "primary" rule must reproduce base_rate_gate_uniform_summary.tsv (mofa_x, significance
  rate) exactly;
- the X gate must not move under permutation.

Run:  .venv/Scripts/python.exe -X utf8 v2/sensitivity/primary_genome_gate.py
Out:  v2/sensitivity/out/primary_genome_gate_{summary,links}.tsv
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
V2 = HERE.parent
sys.path.insert(0, str(V2)); sys.path.insert(0, str(V2 / "calibration")); sys.path.insert(0, str(HERE))
import utils  # noqa: E402
import evidence_tools as et  # noqa: E402
import class_null as cn  # noqa: E402
import base_rate_gate_uniform as bru  # noqa: E402

GATE = utils.EVIDENCE_MAX_BASE_RATE
OUT = HERE / "out"


def main() -> None:
    t0 = time.time()
    assert GATE == 0.2, GATE
    d = bru.load()
    labels, met = d["Target_label"].to_numpy(), d["Metabolite"].to_numpy()
    kegg = d["Metabolite"].str.split("_").str[0]
    xa = d["Source_replication_species_available"].to_numpy(bool)
    rho_e, q_e, rho_y = (d[c].to_numpy() for c in ("Rho_erawijantari", "Q_erawijantari", "Rho_partial"))

    mofa_av = d["MOFA_in_factor_model"] == True  # noqa: E712
    mofa_rate = d[mofa_av].groupby("Metabolite")["MOFA_coloading_call"].apply(lambda s: s.eq(True).mean())
    xa_idx = np.flatnonzero(xa)
    xa_codes, xa_mets = pd.factorize(met[xa_idx])
    xa_n = np.bincount(xa_codes)

    def x_sig_mask(xs, xc):
        rate = np.bincount(xa_codes, weights=(xs | xc)[xa_idx].astype(float)) / xa_n
        return np.isin(met, list(xa_mets[rate > GATE]))

    x_mask = x_sig_mask(*cn.x_calls(rho_e, q_e, rho_y))
    ub = pd.read_csv(OUT / "agora2_target_ubiquity.tsv", sep="\t")
    g_gated = set(ub.loc[ub["genome_ubiquity_unique_species"] > GATE, "kegg"])
    g_mask = kegg.isin(g_gated).to_numpy()
    print(f"genome-gated KEGG targets: {len(g_gated)}; among the 47 targets: {d.loc[g_mask, 'Metabolite'].nunique()}")

    r_av = d[["Source_genomic_producer_available", "Source_genomic_capability_available"]].any(axis=1).to_numpy()
    avail = {"R": r_av, "G": d["Source_gene_level_available"].to_numpy(bool),
             "M": d["Source_mechanistic_available"].to_numpy(bool), "X": xa}
    groups = {c: [g for g in (np.flatnonzero((met == m) & av) for m in pd.unique(met)) if len(g) > 1]
              for c, av in avail.items()}

    def perm_index(cls, rng):
        idx = np.arange(len(d))
        for g in groups[cls]:
            idx[g] = rng.permutation(g)
        return idx

    def stats(tw):
        good = np.isin(tw, ["Supported", "Conclusive"])
        s = {"supported_plus_all": int(good.sum()), "conclusive_all": int((tw == "Conclusive").sum())}
        for lab in cn.LABELS:
            s[f"supported_plus_{lab}"] = int((good & (labels == lab)).sum())
            s[f"conclusive_{lab}"] = int(((tw == "Conclusive") & (labels == lab)).sum())
        return s

    r_block = d[cn.R_COLS].to_numpy()
    g_sup = d["Source_gene_level_support"].to_numpy(bool)
    m_sup = d["Source_mechanistic_support"].to_numpy(bool)
    summary, links = [], []
    for rule, ggate in (("primary", False), ("primary_genome_gate", True)):
        f = d.copy()
        f.loc[(f.Source_mofa_coloading_support == True)  # noqa: E712
              & (f.Metabolite.map(mofa_rate) > GATE), "Source_mofa_coloading_support"] = False
        f.loc[x_mask, "Source_replication_species_support"] = False
        if ggate:
            f.loc[g_mask, "Source_gene_level_support"] = False
        rows = f.to_dict("records")
        observed = cn.tiers(rows)
        obs = stats(observed)
        for i in np.flatnonzero(np.isin(observed, ["Supported", "Conclusive"])):
            links.append({"rule": rule, "Species": rows[i]["Species"], "Metabolite": rows[i]["Metabolite"],
                          "Target_label": rows[i]["Target_label"], "tier": observed[i],
                          "Classes_supporting": et.class_tier(rows[i]).split(" (")[-1].rstrip(")")})
        rng = np.random.default_rng(cn.SEED)
        draws = []
        for _ in range(cn.B):
            ir, ig, im, ix = (perm_index(c, rng) for c in ("R", "G", "M", "X"))
            rb, gs, ms = r_block[ir], g_sup[ig], m_sup[im]
            if ggate:
                gs = gs & ~g_mask
            xs, xc = cn.x_calls(rho_e[ix], q_e[ix], rho_y)
            assert (x_sig_mask(xs, xc) == x_mask).all(), "significance-rate gate moved under permutation"
            xs = xs & ~x_mask
            for i, r in enumerate(rows):
                for j, c in enumerate(cn.R_COLS):
                    r[c] = rb[i, j]
                r["Source_gene_level_support"] = gs[i]
                r["Source_mechanistic_support"] = ms[i]
                if xa[i]:
                    r["Source_replication_species_support"] = bool(xs[i])
                    r["Replication_species_contradicted"] = bool(xc[i])
            draws.append(stats(cn.tiers(rows)))
        dr = pd.DataFrame(draws)
        for k, o in obs.items():
            v = dr[k].to_numpy()
            summary.append({"rule": rule, "statistic": k, "observed": o, "null_mean": round(float(v.mean()), 2),
                            "null_lo95": float(np.percentile(v, 2.5)), "null_hi95": float(np.percentile(v, 97.5)),
                            "p_empirical": round((1 + int((v >= o).sum())) / (1 + cn.B), 4)})
        print(f"{rule:20s} Supported+ {obs['supported_plus_all']}  ({time.time() - t0:.0f} s)", flush=True)

    s = pd.DataFrame(summary)
    uni = pd.read_csv(OUT / "base_rate_gate_uniform_summary.tsv", sep="\t")
    uni = uni[(uni.rule == "mofa_x") & (uni.x_gate == "significance_rate")].set_index("statistic")
    mine = s[s.rule == "primary"].set_index("statistic")
    for k in mine.index:
        for c in ("observed", "null_mean", "null_lo95", "null_hi95", "p_empirical"):
            assert np.isclose(mine.loc[k, c], uni.loc[k, c]), (k, c, mine.loc[k, c], uni.loc[k, c])
    print("primary reproduces base_rate_gate_uniform_summary.tsv (mofa_x, significance rate): OK")
    s.to_csv(OUT / "primary_genome_gate_summary.tsv", sep="\t", index=False)
    pd.DataFrame(links).to_csv(OUT / "primary_genome_gate_links.tsv", sep="\t", index=False)
    print(s[s.statistic.isin(["supported_plus_all", "supported_plus_a_priori_class",
                              "supported_plus_stage_associated", "conclusive_all"])].to_string(index=False))
    gl = pd.DataFrame(links)
    print(gl[gl.rule == "primary_genome_gate"][["Species", "Metabolite", "Classes_supporting"]].to_string(index=False))


if __name__ == "__main__":
    main()
