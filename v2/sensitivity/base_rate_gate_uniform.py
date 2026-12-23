"""Sensitivity (critical review, 2026-12-16, item A1): the 0.2 base-rate gate applied per target
to every source the run left ungated.

The run gates sources R, G and M per target (EVIDENCE_MAX_BASE_RATE = 0.2). It did not gate
the MOFA member of class O per target (one metabolome-wide rate, 0.135, was used; disclosed),
and it did not gate class X at all (not disclosed in v3). This script re-tiers the run with
the gate applied per target to MOFA, to X, to both, and to class O with its two members
pooled, and computes the chance expectation under each rule.

Nothing is redefined here. Tiers come from evidence_tools.class_tier; the null reuses
calibration/class_null.py's helpers, seed, B, permutation groups and X recomputation. The
"as_run" rule must reproduce the run's observed tiers AND v2/calibration/out/
class_null_summary.tsv to the published precision before any alternative is reported.

What X's base rate is (owner decision 2026-12-18, CONTRACTS §5d-viii). Two readings exist:
- "significance_rate" (PRIMARY): the fraction of a target's X-available pairs with
  Erawijantari q < 0.05, whatever the sign. Within-target permutation moves the (rho, q)
  values between pairs but keeps the target's set of q values, so this rate, and the gate it
  sets, is identical in every draw. The script asserts that in every draw.
- "support_rate" (declared sensitivity): the fraction that are significant AND agree in sign
  with the row's own Yachida rho. That rate is recomputed per draw (it is not invariant under
  permutation), and each draw is gated on its own rate. Under it a target is withheld partly
  because its signs replicate, which is why the X-only tier falls below chance.
On the observed table both readings withhold the same targets (asserted), so every observed
count is the same under both; only the null differs. The 16 Dec review's script applied the
observed mask to every draw, which equals the significance-rate null for that reason.
MOFA and predictive support are class O, which the null holds fixed, so their gates are
permutation-invariant and the distinction does not arise for them.

Run:  .venv/Scripts/python.exe -X utf8 v2/sensitivity/base_rate_gate_uniform.py
Out:  v2/sensitivity/out/base_rate_gate_uniform_{summary,links}.tsv
"""
from __future__ import annotations

import sys
import time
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

# name: (gate MOFA per target, gate X per target, pool O's two members per target)
RULES = {
    "as_run": (False, False, False),
    "x": (False, True, False),
    "mofa": (True, False, False),
    "mofa_x": (True, True, False),
    "o_pooled": (False, False, True),
    "o_pooled_x": (False, True, True),
}


def load() -> pd.DataFrame:
    d = pd.read_csv(RUN / "final_evidence_classes_v2.csv", low_memory=False)
    d = d[d["Target_label"] != "not_a_target"].reset_index(drop=True)
    x = pd.read_csv(cn.XTAB, sep="\t")[["Species", "Metabolite", "Rho_erawijantari", "Q_erawijantari"]]
    d = d.merge(x, on=["Species", "Metabolite"], how="left", validate="one_to_one")
    assert (d.apply(et.class_tier, axis=1) == d["Tier_class"]).all(), "tier rule identity check"
    return d


def main() -> None:
    t0 = time.time()
    assert GATE == 0.2, GATE
    d = load()
    labels = d["Target_label"].to_numpy()
    met = d["Metabolite"].to_numpy()
    xa = d["Source_replication_species_available"].to_numpy(bool)
    rho_e, q_e, rho_y = (d[c].to_numpy() for c in ("Rho_erawijantari", "Q_erawijantari", "Rho_partial"))
    xs_obs, _ = cn.x_calls(rho_e, q_e, rho_y)
    assert (xs_obs[xa] == d.loc[xa, "Source_replication_species_support"].to_numpy(bool)).all()

    # per-target rates on the observed table
    mofa_av = d["MOFA_in_factor_model"] == True  # noqa: E712
    mofa_rate = d[mofa_av].groupby("Metabolite")["MOFA_coloading_call"].apply(lambda s: s.eq(True).mean())
    oav = (d.Source_predictive_available == True) | (d.Source_mofa_coloading_available == True)  # noqa: E712
    osup = (((d.Source_predictive_support == True) & (d.Source_predictive_available == True))  # noqa: E712
            | ((d.Source_mofa_coloading_support == True) & (d.Source_mofa_coloading_available == True)))  # noqa: E712
    o_rate = osup[oav].groupby(d.Metabolite[oav]).mean()

    # X rate per target, vectorised over the X-available rows (used per draw)
    xa_idx = np.flatnonzero(xa)
    xa_codes, xa_mets = pd.factorize(met[xa_idx])
    xa_n = np.bincount(xa_codes)

    def x_rate(calls: np.ndarray) -> np.ndarray:
        return np.bincount(xa_codes, weights=calls[xa_idx].astype(float)) / xa_n

    def x_gate_mask(calls: np.ndarray) -> np.ndarray:
        return np.isin(met, list(xa_mets[x_rate(calls) > GATE]))

    # primary: significance rate (q < 0.05, either sign); sensitivity: support rate
    xc_obs = cn.x_calls(rho_e, q_e, rho_y)[1]
    x_mask_sig = x_gate_mask(xs_obs | xc_obs)
    x_mask_sup = x_gate_mask(xs_obs)
    sig_r, sup_r = x_rate(xs_obs | xc_obs), x_rate(xs_obs)
    for k in np.flatnonzero((sig_r > GATE) | (sup_r > GATE)):
        print(f"X gate: {xa_mets[k]}  significance rate {sig_r[k]:.3f}  support rate {sup_r[k]:.3f}"
              f"  (n = {xa_n[k]})")
    assert (x_mask_sig == x_mask_sup).all(), "the two X readings gate different targets on the observed table"
    x_mask_obs = x_mask_sig

    # permutation groups exactly as class_null.py builds them (availability is never gated)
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

    def stats(tw: np.ndarray) -> dict:
        good = np.isin(tw, ["Supported", "Conclusive"])
        s = {"supported_plus_all": int(good.sum()), "conclusive_all": int((tw == "Conclusive").sum())}
        for lab in cn.LABELS:
            s[f"supported_plus_{lab}"] = int((good & (labels == lab)).sum())
            s[f"conclusive_{lab}"] = int(((tw == "Conclusive") & (labels == lab)).sum())
        return s

    def masked(gate_mofa: bool, pool_o: bool) -> pd.DataFrame:
        f = d.copy()
        if pool_o:
            f.loc[f.Metabolite.map(o_rate) > GATE, ["Source_predictive_support", "Source_mofa_coloading_support"]] = False
        if gate_mofa:
            f.loc[(f.Source_mofa_coloading_support == True)  # noqa: E712
                  & (f.Metabolite.map(mofa_rate) > GATE), "Source_mofa_coloading_support"] = False
        return f

    summary, links = [], []
    r_block_all = d[cn.R_COLS].to_numpy()
    g_all = d["Source_gene_level_support"].to_numpy(bool)
    m_all = d["Source_mechanistic_support"].to_numpy(bool)

    for rule, (gate_mofa, gate_x, pool_o) in RULES.items():
        f = masked(gate_mofa, pool_o)
        if gate_x:
            f.loc[x_mask_obs, "Source_replication_species_support"] = False
        rows = f.to_dict("records")
        observed = cn.tiers(rows)
        obs = stats(observed)
        keep = np.isin(observed, ["Supported", "Conclusive"])
        for i in np.flatnonzero(keep):
            links.append({"rule": rule, "Species": rows[i]["Species"], "Metabolite": rows[i]["Metabolite"],
                          "Target_label": rows[i]["Target_label"], "tier": observed[i],
                          "Classes_supporting": et.class_tier(rows[i]).split(" (")[-1].rstrip(")")})

        x_modes = ("significance_rate", "support_rate") if gate_x else ("none",)
        draws = {m: [] for m in x_modes}
        rng = np.random.default_rng(cn.SEED)
        for _ in range(cn.B):
            ir, ig, im, ix = (perm_index(c, rng) for c in ("R", "G", "M", "X"))
            rb, gs, ms = r_block_all[ir], g_all[ig], m_all[im]
            xs, xc = cn.x_calls(rho_e[ix], q_e[ix], rho_y)
            for i, r in enumerate(rows):
                for j, c in enumerate(cn.R_COLS):
                    r[c] = rb[i, j]
                r["Source_gene_level_support"] = gs[i]
                r["Source_mechanistic_support"] = ms[i]
                if xa[i]:
                    r["Replication_species_contradicted"] = bool(xc[i])
            for mode in x_modes:
                xg = xs.copy()
                if mode == "significance_rate":
                    assert (x_gate_mask(xs | xc) == x_mask_sig).all(), "significance-rate gate moved under permutation"
                    xg &= ~x_mask_sig
                elif mode == "support_rate":
                    xg &= ~x_gate_mask(xs)
                for i in xa_idx:
                    rows[i]["Source_replication_species_support"] = bool(xg[i])
                draws[mode].append(stats(cn.tiers(rows)))

        for mode, dl in draws.items():
            dr = pd.DataFrame(dl)
            for k, o in obs.items():
                v = dr[k].to_numpy()
                mean = float(v.mean())
                summary.append({
                    "rule": rule, "x_gate": mode, "statistic": k, "observed": o,
                    "null_mean": round(mean, 2),
                    "null_lo95": float(np.percentile(v, 2.5)), "null_hi95": float(np.percentile(v, 97.5)),
                    "p_empirical": round((1 + int((v >= o).sum())) / (1 + cn.B), 4),
                    "expected_false_share": round(mean / o, 3) if o else np.nan,
                })
        print(f"{rule:11s} Supported+ {obs['supported_plus_all']:3d}  CRC {obs['supported_plus_stage_associated']}"
              f"  Conclusive {obs['conclusive_all']}  ({time.time() - t0:.0f} s)")

    s = pd.DataFrame(summary)
    # reproduction: the as_run rule must equal the published class null exactly
    pub = pd.read_csv(V2 / "calibration" / "out" / "class_null_summary.tsv", sep="\t").set_index("statistic")
    mine = s[s.rule == "as_run"].set_index("statistic")
    for k in pub.index:
        for c in ("observed", "null_mean", "null_lo95", "null_hi95"):
            assert np.isclose(mine.loc[k, c], pub.loc[k, c]), (k, c, mine.loc[k, c], pub.loc[k, c])
        assert np.isclose(mine.loc[k, "p_empirical"], pub.loc[k, "p_empirical"], atol=5e-4), k
    print("as_run reproduces v2/calibration/out/class_null_summary.tsv: OK")

    OUT.mkdir(exist_ok=True)
    s.to_csv(OUT / "base_rate_gate_uniform_summary.tsv", sep="\t", index=False)
    pd.DataFrame(links).to_csv(OUT / "base_rate_gate_uniform_links.tsv", sep="\t", index=False)
    print(s[s.statistic.isin(["supported_plus_all", "supported_plus_stage_associated", "conclusive_all"])]
          .to_string(index=False))


if __name__ == "__main__":
    main()
