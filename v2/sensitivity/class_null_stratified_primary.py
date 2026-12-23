"""Sensitivity (22 Dec 2026): the prevalence-stratified null under the primary rule.

class_null_stratified.py permutes each non-O class within metabolite x species-prevalence
tertile, but only for the rule as implemented (82 links; null 45 -> 48). The primary rule
(CONTRACTS 5d-viii: the 0.2 base-rate gate per target on every source, X on its
significance rate) had only the unstratified null (base_rate_gate_uniform.py, 13 vs 5.01).
This script runs the stratified null for both rules from one code path.

Nothing is redefined:
- strata and tertile cut points come from class_null_stratified.prevalence_tertile;
- the MOFA mask and the X significance-rate mask are built exactly as in base_rate_gate_uniform.py;
- tiers come from calibration/class_null.py (evidence_tools.class_tier), with the same B and seed.
Checks before anything is written:
- the "as_run" rule must reproduce v2/sensitivity/out/class_null_stratified_summary.tsv;
- the primary rule's observed counts must equal base_rate_gate_uniform_summary.tsv (mofa_x);
- the X significance-rate gate must be identical in every draw. Permuting within
  metabolite x tertile keeps each target's set of q values, so this is asserted, not assumed.

Run:  .venv/Scripts/python.exe -X utf8 v2/sensitivity/class_null_stratified_primary.py
Out:  v2/sensitivity/out/class_null_stratified_primary_summary.tsv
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
import class_null as cn  # noqa: E402
import class_null_stratified as cns  # noqa: E402
import base_rate_gate_uniform as bru  # noqa: E402

GATE = utils.EVIDENCE_MAX_BASE_RATE
OUT = HERE / "out"


def main() -> None:
    t0 = time.time()
    assert GATE == 0.2, GATE
    d = bru.load()
    d["tertile"], cuts = cns.prevalence_tertile(d["Species"])
    labels, met = d["Target_label"].to_numpy(), d["Metabolite"].to_numpy()
    xa = d["Source_replication_species_available"].to_numpy(bool)
    rho_e, q_e, rho_y = (d[c].to_numpy() for c in ("Rho_erawijantari", "Q_erawijantari", "Rho_partial"))

    # gates, as in base_rate_gate_uniform.py
    mofa_av = d["MOFA_in_factor_model"] == True  # noqa: E712
    mofa_rate = d[mofa_av].groupby("Metabolite")["MOFA_coloading_call"].apply(lambda s: s.eq(True).mean())
    xa_idx = np.flatnonzero(xa)
    xa_codes, xa_mets = pd.factorize(met[xa_idx])
    xa_n = np.bincount(xa_codes)

    def x_sig_mask(xs, xc):
        rate = np.bincount(xa_codes, weights=(xs | xc)[xa_idx].astype(float)) / xa_n
        return np.isin(met, list(xa_mets[rate > GATE]))

    xs0, xc0 = cn.x_calls(rho_e, q_e, rho_y)
    x_mask = x_sig_mask(xs0, xc0)

    # strata and permutation groups exactly as class_null_stratified.py builds them
    r_av = d[["Source_genomic_producer_available", "Source_genomic_capability_available"]].any(axis=1).to_numpy()
    avail = {"R": r_av, "G": d["Source_gene_level_available"].to_numpy(bool),
             "M": d["Source_mechanistic_available"].to_numpy(bool), "X": xa}
    strata = d["Metabolite"].astype(str) + "|" + d["tertile"].astype(str)
    groups = {c: [g for g in (np.flatnonzero((strata == s).to_numpy() & av) for s in strata.unique())
                  if len(g) > 1] for c, av in avail.items()}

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
    summary = []
    for rule, gated in (("as_run", False), ("primary", True)):
        f = d.copy()
        if gated:
            f.loc[(f.Source_mofa_coloading_support == True)  # noqa: E712
                  & (f.Metabolite.map(mofa_rate) > GATE), "Source_mofa_coloading_support"] = False
            f.loc[x_mask, "Source_replication_species_support"] = False
        rows = f.to_dict("records")
        obs = stats(cn.tiers(rows))
        rng = np.random.default_rng(cn.SEED)
        draws = []
        for b in range(cn.B):
            ir, ig, im, ix = (perm_index(c, rng) for c in ("R", "G", "M", "X"))
            rb, gs, ms = r_block[ir], g_sup[ig], m_sup[im]
            xs, xc = cn.x_calls(rho_e[ix], q_e[ix], rho_y)
            if gated:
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
            summary.append({"rule": rule, "statistic": k, "observed": o,
                            "strat_null_mean": round(float(v.mean()), 2),
                            "strat_lo95": float(np.percentile(v, 2.5)), "strat_hi95": float(np.percentile(v, 97.5)),
                            "strat_p": round((1 + int((v >= o).sum())) / (1 + cn.B), 4),
                            "strat_false_share": round(float(v.mean()) / o, 3) if o else np.nan})
        print(f"{rule:8s} Supported+ {obs['supported_plus_all']}  ({time.time() - t0:.0f} s)", flush=True)

    s = pd.DataFrame(summary)
    old = pd.read_csv(OUT / "class_null_stratified_summary.tsv", sep="\t").set_index("statistic")
    mine = s[s.rule == "as_run"].set_index("statistic")
    for k in old.index:
        for c in ("observed", "strat_null_mean", "strat_lo95", "strat_hi95", "strat_p"):
            assert np.isclose(mine.loc[k, c], old.loc[k, c]), (k, c, mine.loc[k, c], old.loc[k, c])
    print("as_run reproduces class_null_stratified_summary.tsv: OK")
    uni = pd.read_csv(OUT / "base_rate_gate_uniform_summary.tsv", sep="\t")
    uni = uni[(uni.rule == "mofa_x") & (uni.x_gate == "significance_rate")].set_index("statistic")["observed"]
    prim = s[s.rule == "primary"].set_index("statistic")["observed"]
    assert (prim == uni.reindex(prim.index)).all(), "primary observed counts differ from base_rate_gate_uniform"
    print("primary observed counts equal base_rate_gate_uniform (mofa_x): OK")
    s.to_csv(OUT / "class_null_stratified_primary_summary.tsv", sep="\t", index=False)
    print("tertile cut points:", np.round(cuts, 3))
    print(s[s.statistic.isin(["supported_plus_all", "supported_plus_a_priori_class",
                              "supported_plus_stage_associated", "conclusive_all"])].to_string(index=False))


if __name__ == "__main__":
    main()
