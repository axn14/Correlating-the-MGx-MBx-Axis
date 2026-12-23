"""EXPLORATORY FOLLOW-UP, 23 December 2026. NOT part of the v3 manuscript.

Written after the v3 primary result was known, to ask whether the manuscript's negative finding
is an artefact of its estimand (one species per metabolite) rather than evidence about microbial
origin. Nothing here may be cited in v3; it is the groundwork for a separate, pre-registered
study. See writeup/v3/plans/appraisal_2026-12-23/ for the audit that sets these limits.

Two questions, neither of which names a species:

1. GENE-CENTRIC. Does the summed abundance of a target's producing-enzyme gene families track
   the metabolite across samples, irrespective of which species carries them? This drops the
   HUMAnN species-assignment step, which the audit identified as a survivorship filter: reads of
   conserved genes go to `unclassified`, so only genomically distinctive species keep
   attributable reads.

2. GUILD. Does the summed relative abundance of the species that carry the enzyme track the
   metabolite? This is the direct test of many-to-one production, which the per-target base-rate
   gate withholds evidence for by design.

Both are correlational and both re-read the same cohort, so neither can establish production,
direction, or a species. A positive result would say the estimand was too narrow; a negative
result would say the negative finding is not an artefact of the estimand. That is the whole
claim either can support.

NULLS. The objection to both tests is that any large set of genes or species tracks total
community composition. Each observed statistic is therefore compared with B matched random sets
of the same size:
  - genes: drawn from v2/genes/out/gf_background_long.tsv.gz, the prevalence-matched background
    built 2026-11-08 (seed 20261108, 5x the target count), matched here on prevalence decile;
  - species: drawn from the 500 analysed species, matched on prevalence decile.
Empirical two-sided p is the share of matched draws with |rho| >= |rho_observed|.

Estimator, covariates and sample set are the manuscript's: partial Spearman on ranks residualised
against age, BMI, sex, Brinkman index, alcohol and sequencing depth, in the 277 primary samples.

Run:  .venv/Scripts/python.exe -X utf8 v2/followup/guild_gene_centric.py
Out:  v2/followup/out/{gene_centric,guild}_results.tsv, followup_summary.json
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
V2 = HERE.parent
sys.path.insert(0, str(V2))
import utils  # noqa: E402

OUT = HERE / "out"
RUN = Path("D:/KI Research-dardel/20261112T100147Z_fb7bf68/Results/tables")
B = 1000
SEED = 20261223
MIN_SET = 3            # a set of fewer than 3 carriers is not a guild
MIN_CARRIER_SAMPLES = 10   # the manuscript's own floor for counting a carrier


def partial_resid(x: np.ndarray, Z: np.ndarray) -> np.ndarray:
    """Rank-residualise x on the ranked covariates Z (the manuscript's estimator)."""
    r = stats.rankdata(x, axis=0).astype(float)
    return r - Z @ np.linalg.lstsq(Z, r, rcond=None)[0]


def rho_p(a: np.ndarray, b: np.ndarray, k: int):
    n = len(a)
    r = float(np.corrcoef(a, b)[0, 1])
    df = n - 2 - k
    t = abs(r) * np.sqrt(df / max(1 - r ** 2, 1e-12))
    return r, float(2 * stats.t.sf(t, df))


def design():
    d = utils.DATA_DIR
    meta = pd.read_csv(d / "YACHIDA-CRC-2019 metadata.tsv", sep="\t", dtype={"Sample": str})
    meta["group"] = meta["Study.Group"].map(utils.STAGE_GROUP_MAP)
    keep = meta[meta["group"].isin(["Healthy", "Early_CRC", "Advanced_CRC"])].set_index("Sample")
    assert len(keep) == 277, len(keep)
    mt = pd.read_csv(d / "YACHIDA-CRC-2019 mtb.tsv", sep="\t", dtype={"Sample": str})
    mt = mt[mt["Sample"].isin(keep.index)]
    mt_t, _ = utils.transform_metabolites(utils.filter_by_prevalence(mt, utils.PREVALENCE_MTB))
    mt_t = mt_t.set_index("Sample")
    sp = pd.read_csv(d / "YACHIDA-CRC-2019 species.tsv", sep="\t", dtype={"Sample": str})
    sp = sp[sp["Sample"].isin(mt_t.index)].set_index("Sample").loc[mt_t.index]
    sp.columns = [c.split("s__")[-1].strip() for c in sp.columns]
    sp = sp.T.groupby(level=0).sum().T
    dep = pd.read_csv(V2 / "targets" / "out" / "sample_depth_proxy.tsv", sep="\t",
                      dtype={"Sample": str}).set_index("Sample")["log10_bytes"]
    m = keep.loc[mt_t.index]
    Zr = pd.DataFrame({"Age": m["Age"], "BMI": m["BMI"], "Male": (m["Gender"] == "Male").astype(float),
                       "Brinkman": pd.to_numeric(m["Brinkman Index"], errors="coerce"),
                       "Alcohol": pd.to_numeric(m["Alcohol"], errors="coerce"),
                       "Depth": dep.reindex(mt_t.index)}, index=mt_t.index)
    ok = Zr.notna().all(axis=1)
    Z = np.column_stack([np.ones(ok.sum())] + [stats.rankdata(Zr.loc[ok, c]) for c in Zr.columns])
    return mt_t[ok], sp[ok], Z, Zr.shape[1]


def target_ecs() -> dict[str, set[str]]:
    """kegg -> producing ECs: the curated class, plus the AGORA2 route for the CRC targets."""
    ecs = {k: set(v) for k, v in {**utils.POLYAMINE_EC, **utils.ARGININE_ROUTE_EC}.items()}
    ag = pd.read_csv(V2 / "sensitivity" / "out" / "agora2_producing_ecs.tsv", sep="\t")
    for r in ag[ag["in_current_route"]].itertuples():
        ecs.setdefault(r.kegg, set()).add(r.ec)
    return ecs


def main() -> None:
    t0 = time.time()
    OUT.mkdir(exist_ok=True)
    rng = np.random.default_rng(SEED)
    mt, sp, Z, k_cov = design()
    cw = pd.read_csv(V2 / "genes" / "out" / "sample_crosswalk.tsv", sep="\t", dtype=str)
    acc2s = cw.set_index("Accession")["Sample"]

    summ = pd.read_csv(V2 / "genes" / "out" / "gf_targets_summary.tsv", sep="\t")
    summ["ecs"] = summ["ecs"].fillna("")
    # community total per family: the unpiped row. "|unclassified" rows are a *part* of that
    # total, so including them would double-count the reads HUMAnN could not assign.
    comm = summ[~summ["stratified"].astype(bool) & ~summ["row"].str.contains("|", regex=False)]
    strat = summ[summ["stratified"].astype(bool)]
    ecs_of = {r.row: set(e for e in r.ecs.split(";") if e) for r in comm.itertuples()}
    tec = target_ecs()

    # carrier lists for the CRC-associated targets: only the row INDEX of their gene families
    # came back from Dardel (gf_stage_rows.tsv.gz), not the per-sample abundances, so those
    # targets can enter the guild test but not the gene-centric one.
    sr = pd.read_csv(V2 / "genes" / "out" / "gf_stage_rows.tsv.gz", sep="\t")
    scl = pd.read_csv(V2 / "genes" / "out" / "stage_clusters.tsv", sep="\t")
    ec_fams = scl.groupby("ec")["uniref90"].apply(set).to_dict()

    gl = pd.read_csv(V2 / "genes" / "out" / "gf_targets_long.tsv.gz", sep="\t")
    gl["Sample"] = gl["sample"].map(acc2s)
    gl = gl[gl["Sample"].isin(mt.index)]
    bg = pd.read_csv(V2 / "genes" / "out" / "gf_background_long.tsv.gz", sep="\t")
    bg["Sample"] = bg["sample"].map(acc2s)
    bg = bg[bg["Sample"].isin(mt.index) & ~bg["row"].str.contains("|", regex=False)]

    def wide(long: pd.DataFrame) -> pd.DataFrame:
        w = long.pivot_table(index="Sample", columns="row", values="abundance", aggfunc="sum", fill_value=0.0)
        return w.reindex(mt.index).fillna(0.0)

    G = wide(gl[gl["row"].isin(set(comm["row"]))])
    BGW = wide(bg)
    print(f"gene matrix {G.shape}, background {BGW.shape}  [{time.time() - t0:.0f}s]", flush=True)

    prev_g = (G > 0).mean()
    prev_b = (BGW > 0).mean()
    dec_b = pd.cut(prev_b, np.linspace(0, 1, 11), include_lowest=True, labels=False)
    pool_by_dec = {d: list(dec_b[dec_b == d].index) for d in range(10)}

    sp_rel = sp.div(sp.sum(axis=1), axis=0)
    prev_s = (sp_rel > 0).mean()
    dec_s = pd.cut(prev_s, np.linspace(0, 1, 11), include_lowest=True, labels=False)
    spool_by_dec = {d: list(dec_s[dec_s == d].index) for d in range(10)}

    def logsum(df: pd.DataFrame, cols) -> np.ndarray:
        v = df[list(cols)].sum(axis=1).to_numpy(float)
        nz = v[v > 0]
        return np.log10(v + (nz.min() / 2 if len(nz) else 1e-12))

    def matched_draw(by_dec, decs, counts, rng):
        out = []
        for d, n in counts.items():
            pool = by_dec.get(d, [])
            if not pool:
                continue
            out += list(rng.choice(pool, size=min(n, len(pool)), replace=False))
        return out

    gene_rows, guild_rows = [], []
    reg = pd.read_csv(V2 / "targets" / "out" / "target_registry.tsv", sep="\t")
    reg = reg.dropna(subset=["kegg"])

    for r in reg.itertuples():
        kegg, target, label = r.kegg, r.target, r.label
        if target not in mt.columns or kegg not in tec:
            continue
        fams = [u for u, e in ecs_of.items() if e & tec[kegg] and u in G.columns]
        y = partial_resid(mt[target].to_numpy(float), Z)

        # ---- gene-centric (curated route only: see note on gf_stage_rows above)
        if len(fams) >= MIN_SET:
            x = partial_resid(logsum(G, fams), Z)
            rho, p_t = rho_p(x, y, k_cov)
            counts = pd.Series(pd.cut(prev_g[fams], np.linspace(0, 1, 11), include_lowest=True,
                                      labels=False)).value_counts().to_dict()
            null = np.empty(B)
            for b in range(B):
                s_ = matched_draw(pool_by_dec, dec_b, counts, rng)
                null[b] = np.corrcoef(partial_resid(logsum(BGW, s_), Z), y)[0, 1] if len(s_) >= MIN_SET else np.nan
            nv = null[~np.isnan(null)]
            gene_rows.append({"kegg": kegg, "target": target, "label": label, "n_families": len(fams),
                              "rho": rho, "p_t": p_t, "null_mean_abs": float(np.abs(nv).mean()),
                              "null_p": float((1 + (np.abs(nv) >= abs(rho)).sum()) / (1 + len(nv))),
                              "n_null": len(nv)})

        # ---- guild: carriers from the curated extract, or from the stage row index
        st = strat[strat["uniref90"].isin(set(comm.loc[comm["row"].isin(fams), "uniref90"]))]
        carr = set(st[st["n_samples_nz"] >= MIN_CARRIER_SAMPLES]["species"].dropna())
        sfams = set().union(*(ec_fams.get(e, set()) for e in tec[kegg])) if tec.get(kegg) else set()
        if sfams:
            ss = sr[sr["uniref90"].isin(sfams) & (sr["n_nz_cohort"] >= MIN_CARRIER_SAMPLES)]
            carr |= set(ss["species"].dropna())
        carr = {c.split("s__")[-1].replace("_", " ") for c in carr}
        members = [c for c in sp_rel.columns if c in carr or c.replace("_", " ") in carr]
        if len(members) < MIN_SET:
            continue
        xg = partial_resid(logsum(sp_rel, members), Z)
        rho_g, p_g = rho_p(xg, y, k_cov)
        cs = pd.Series(pd.cut(prev_s[members], np.linspace(0, 1, 11), include_lowest=True,
                              labels=False)).value_counts().to_dict()
        nullg = np.empty(B)
        for b in range(B):
            s_ = matched_draw(spool_by_dec, dec_s, cs, rng)
            nullg[b] = np.corrcoef(partial_resid(logsum(sp_rel, s_), Z), y)[0, 1] if len(s_) >= MIN_SET else np.nan
        ng = nullg[~np.isnan(nullg)]
        guild_rows.append({"kegg": kegg, "target": target, "label": label, "n_species": len(members),
                           "rho": rho_g, "p_t": p_g, "null_mean_abs": float(np.abs(ng).mean()),
                           "null_p": float((1 + (np.abs(ng) >= abs(rho_g)).sum()) / (1 + len(ng))),
                           "n_null": len(ng)})
        gp = f"genes {len(fams):4d} rho {gene_rows[-1]['rho']:+.3f} p {gene_rows[-1]['null_p']:.3f}" \
            if gene_rows and gene_rows[-1]["kegg"] == kegg else "genes    -  (not extracted)    "
        print(f"  {target:30s} {label[:5]:5s} {gp} | guild {len(members):3d} rho {rho_g:+.3f} "
              f"p {guild_rows[-1]['null_p']:.3f}", flush=True)

    gdf, qdf = pd.DataFrame(gene_rows), pd.DataFrame(guild_rows)
    for df, nm in ((gdf, "gene_centric"), (qdf, "guild")):
        v = df.dropna(subset=["null_p"])
        df["null_q"] = np.nan
        if len(v):
            from statsmodels.stats.multitest import multipletests
            df.loc[v.index, "null_q"] = multipletests(v["null_p"], method="fdr_bh")[1]
        df.to_csv(OUT / f"{nm}_results.tsv", sep="\t", index=False)

    res = {"B": B, "seed": SEED, "n_targets_gene": int(len(gdf)), "n_targets_guild": int(len(qdf)),
           "guild_crc_targets": int((qdf["label"] == "stage_associated").sum()),
           "gene_sig_null_q05": int((gdf["null_q"] < 0.05).sum()),
           "guild_sig_null_q05": int((qdf["null_q"] < 0.05).sum()),
           "gene_sig_t_q05_only": int(((gdf["p_t"] < 0.05) & (gdf["null_q"] >= 0.05)).sum()),
           "runtime_s": round(time.time() - t0, 1)}
    (OUT / "followup_summary.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
