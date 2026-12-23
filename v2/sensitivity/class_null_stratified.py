"""Sensitivity (Phase 1 audit, 2026-11-30): prevalence-stratified tier-rule null.

calibration/class_null.py (CONTRACTS 5d-vi(1)) permutes each non-O class within
metabolite. A common species has more chances to be called by every class at once, so a
within-metabolite shuffle that mixes common and rare species can understate chance
agreement. Here each class is permuted within metabolite x species-prevalence tertile.
Prevalence = share of the 277 primary Yachida samples with the species > 0; tertile cut
points come from the 500 analysed species. Everything else (B = 1000, seed, X recomputed
from (rho, q) against the row's own sign, identity check, tiers from
evidence_tools.class_tier) is calibration/class_null.py's own code path.
Writes v2/sensitivity/out/class_null_stratified_{summary.tsv,draws.tsv.gz}.
"""
from __future__ import annotations
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd
HERE = Path(__file__).resolve().parent
V2 = HERE.parent
sys.path.insert(0, str(V2)); sys.path.insert(0, str(V2 / "calibration"))
import utils  # noqa: E402
import class_null as cn  # noqa: E402
RUN = Path("D:/KI Research-dardel/20261112T100147Z_fb7bf68")


def prevalence_tertile(species: pd.Series) -> pd.Series:
    meta = pd.read_csv(utils.DATA_DIR / "YACHIDA-CRC-2019 metadata.tsv", sep="\t", dtype={"Sample": str})
    prim = meta.loc[meta["Study.Group"].map(utils.STAGE_GROUP_MAP).isin(
        ["Healthy", "Early_CRC", "Advanced_CRC"]), "Sample"]
    assert len(prim) == 277, len(prim)
    sp = pd.read_csv(utils.DATA_DIR / "YACHIDA-CRC-2019 species.tsv", sep="\t", dtype={"Sample": str})
    sp = sp[sp["Sample"].isin(prim)].set_index("Sample")
    sp.columns = [c.split("s__")[-1].strip() for c in sp.columns]
    sp = sp.T.groupby(level=0).sum().T
    prev = (sp > 0).mean()
    s500 = pd.read_csv(RUN / "Results/tables/YACHIDA-CRC-2019_metabolome_partial_correlations_v2.csv",
                       usecols=["Species"])["Species"].unique()
    missing = [s for s in s500 if s not in prev.index]
    assert not missing, missing[:5]
    cuts = np.quantile(prev.loc[s500], [1 / 3, 2 / 3])
    t = np.digitize(prev.reindex(species).to_numpy(), cuts)
    return pd.Series(t, index=species.index), cuts


def main() -> None:
    t0 = time.time()
    d = pd.read_csv(RUN / "Results/tables/final_evidence_classes_v2.csv", low_memory=False)
    d = d[d["Target_label"] != "not_a_target"].reset_index(drop=True)
    x = pd.read_csv(cn.XTAB, sep="\t")[["Species", "Metabolite", "Rho_erawijantari", "Q_erawijantari"]]
    d = d.merge(x, on=["Species", "Metabolite"], how="left", validate="one_to_one")
    d["tertile"], cuts = prevalence_tertile(d["Species"])
    xa = d["Source_replication_species_available"].to_numpy(bool)
    rows = d.to_dict("records")
    observed = cn.tiers(rows)
    assert (observed == d["Tier_class"].map(cn.tier_word).to_numpy()).all(), "identity check failed"
    labels = d["Target_label"].to_numpy()
    r_av = d[["Source_genomic_producer_available", "Source_genomic_capability_available"]].any(axis=1).to_numpy()
    avail = {"R": r_av, "G": d["Source_gene_level_available"].to_numpy(bool),
             "M": d["Source_mechanistic_available"].to_numpy(bool), "X": xa}
    strata = d["Metabolite"].astype(str) + "|" + d["tertile"].astype(str)
    groups = {c: [g for g in (np.flatnonzero((strata == s).to_numpy() & av) for s in strata.unique())
                  if len(g) > 1] for c, av in avail.items()}
    r_block = d[cn.R_COLS].to_numpy()
    g_sup = d["Source_gene_level_support"].to_numpy(bool)
    m_sup = d["Source_mechanistic_support"].to_numpy(bool)
    rho_e, q_e, rho_y = (d[c].to_numpy() for c in ("Rho_erawijantari", "Q_erawijantari", "Rho_partial"))

    def perm_index(cls, rng):
        idx = np.arange(len(d))
        for g in groups[cls]:
            idx[g] = rng.permutation(g)
        return idx

    def stats(t):
        good = np.isin(t, ["Supported", "Conclusive"])
        s = {"supported_plus_all": int(good.sum()), "conclusive_all": int((t == "Conclusive").sum())}
        for lab in cn.LABELS:
            s[f"supported_plus_{lab}"] = int((good & (labels == lab)).sum())
            s[f"conclusive_{lab}"] = int(((t == "Conclusive") & (labels == lab)).sum())
        return s

    obs = stats(observed)
    rng = np.random.default_rng(cn.SEED)
    draws = []
    for b in range(cn.B):
        ir, ig, im, ix = (perm_index(c, rng) for c in ("R", "G", "M", "X"))
        rb, gs, ms = r_block[ir], g_sup[ig], m_sup[im]
        xs, xc = cn.x_calls(rho_e[ix], q_e[ix], rho_y)
        for i, r in enumerate(rows):
            for j, c in enumerate(cn.R_COLS):
                r[c] = rb[i, j]
            r["Source_gene_level_support"] = gs[i]
            r["Source_mechanistic_support"] = ms[i]
            if xa[i]:
                r["Source_replication_species_support"] = bool(xs[i])
                r["Replication_species_contradicted"] = bool(xc[i])
        draws.append(stats(cn.tiers(rows)))
        if (b + 1) % 200 == 0:
            print(f"  {b + 1}/{cn.B}  [{time.time() - t0:.0f} s]", flush=True)
    dr = pd.DataFrame(draws)
    dr.to_csv(HERE / "out" / "class_null_stratified_draws.tsv.gz", sep="\t", index_label="draw")
    base = pd.read_csv(V2 / "calibration" / "out" / "class_null_summary.tsv", sep="\t").set_index("statistic")
    summ = []
    for k, o in obs.items():
        v = dr[k].to_numpy()
        summ.append({"statistic": k, "observed": o,
                     "strat_null_mean": round(float(v.mean()), 2),
                     "strat_lo95": float(np.percentile(v, 2.5)), "strat_hi95": float(np.percentile(v, 97.5)),
                     "strat_p": round((1 + int((v >= o).sum())) / (1 + cn.B), 4),
                     "strat_false_share": round(float(v.mean()) / o, 3) if o else None,
                     "unstrat_null_mean": base.loc[k, "null_mean"], "unstrat_p": base.loc[k, "p_empirical"]})
    summ = pd.DataFrame(summ)
    summ.to_csv(HERE / "out" / "class_null_stratified_summary.tsv", sep="\t", index=False)
    print("prevalence tertile cut points (share of 277):", np.round(cuts, 3))
    print("permuted groups:", {c: len(g) for c, g in groups.items()})
    print(summ.to_string(index=False))


if __name__ == "__main__":
    main()
