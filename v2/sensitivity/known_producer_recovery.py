"""Sensitivity (critical review 2026-12-16, item A5; revision plan Phase 2.4): how often the
evidence standard recovers a species-metabolite pair that is already known, from primary
literature, to be a producer pair.

Review A5 says the standard's detection sensitivity is never demonstrated. This script
measures it against a fixed ground-truth set, and separates the two stages that can lose a
known pair:

  stage 1, the candidate screen: the pair must be significant (BH q < 0.05) in the partial
           Spearman association, or the standard never sees it;
  stage 2, the evidence standard: the pair must reach Supported or better.

Both rates are reported (owner decision, 19 Dec 2026, task #57): the end-to-end rate over all
known pairs, and the rate over the pairs the standard actually saw.

GROUND TRUTH, fixed before any number here was computed. A pair is admitted only if a primary
paper demonstrates the ORGANISM ITSELF making the metabolite (purified enzyme, knockout,
defined culture or isotope tracing) and the species is in the cohort's analysed set. No
reviews, no congeners, no genome-only inference. Sources are in
writeup/v3/plans/known_producer_recovery_2026-12-19.md, with PMIDs.

Excluded because the species is not in the cohort at all: Morganella morganii (histamine),
Clostridium sporogenes (tryptamine, phenethylamine), Lactobacillus brevis (GABA, tyramine).

The tier rule is NOT redefined here: evidence_tools.class_tier is imported and its identity
against the run's own Tier_class is asserted before anything is reported, as verify_numbers.py
does. The run's own values are reproduced before the alternative is computed (Methods 305-306).

Run:  .venv/Scripts/python.exe -X utf8 v2/sensitivity/known_producer_recovery.py
Out:  v2/sensitivity/out/known_producer_recovery{,_summary}.tsv
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
V2 = HERE.parent
sys.path.insert(0, str(V2))
import evidence_tools as et  # noqa: E402

RUN = Path("D:/KI Research-dardel/20261112T100147Z_fb7bf68/Results/tables")
CLASSES = RUN / "final_evidence_classes_v2.csv"
SCREEN = RUN / "YACHIDA-CRC-2019_metabolome_partial_correlations_v2.csv"
OUT = HERE / "out"

SET_PROVENANCE = """The set was assembled on 19 December 2026, after the results existed, so it is post hoc in
the same sense as every other analysis in this section. One further contamination is recorded
explicitly rather than left for a reader to find: three of the eight pairs had already been
examined in this project before they were admitted here, and their tier was therefore known at
the moment of inclusion. Those three are flagged OUTCOME_KNOWN below. The remaining five were
added from literature search without their tier being consulted first. Both subsets are
reported, because the headline rate is not interpretable without them."""

# pairs whose tier was already known when the set was built:
#  - R. gnavus with tryptamine and with phenethylamine: in the revision plan's "already
#    established" table since 6 Dec, and reported in the manuscript as Supported.
#  - E. faecalis with tyramine: examined earlier in the same session in the Phase 0b
#    producer/consumer review, which recorded that it is among the 13 links the gate leaves.
OUTCOME_KNOWN = {
    ("Ruminococcus_B gnavus", "C00398_Tryptamine"),
    ("Ruminococcus_B gnavus", "C05332_Phenethylamine"),
    ("Enterococcus faecalis", "C00483_Tyramine"),
}

# species, metabolite, short name, evidence, PMID
GROUND_TRUTH = [
    ("Escherichia coli", "C01672_Cadaverine", "cadaverine",
     "CadBA lysine decarboxylase; cadaverine produced under acid/phosphate starvation", "17209032"),
    ("Escherichia coli", "C00179_Agmatine", "agmatine",
     "AdiA arginine decarboxylase with AdiC arginine/agmatine antiporter; mutants defective", "12867448"),
    ("Escherichia coli", "C00134_Putrescine", "putrescine",
     "speF ornithine decarboxylase converts ornithine to putrescine; knockout raises ornithine", "16933036"),
    ("Enterococcus faecalis", "C00483_Tyramine", "tyramine",
     "tdc insertional mutant abolishes 1,000 ug/ml tyramine production; growth unaffected", "12089039"),
    ("Enterococcus faecalis", "C00134_Putrescine", "putrescine",
     "agmatine deiminase and putrescine transcarbamylase cloned, purified, crystallised", "17028272"),
    ("Ruminococcus_B gnavus", "C00398_Tryptamine", "tryptamine",
     "purified decarboxylase, tryptophan native substrate, >1000-fold selectivity", "25263219"),
    ("Ruminococcus_B gnavus", "C05332_Phenethylamine", "phenethylamine",
     "distinct aromatic decarboxylase (Zhai 2023, Sugiyama 2022), not the cluster our reads detect", "36857200"),
    ("Bacteroides fragilis", "C00334_GABA", "GABA",
     "Bacteroides spp. produce large quantities of GABA; GABA-dependent co-culture bioassay", "30531975"),
]

SUPPORTED_PLUS = ("Supported", "Conclusive")


def main() -> None:
    OUT.mkdir(exist_ok=True)
    d_all = pd.read_csv(CLASSES, low_memory=False)
    # the same frame verify_numbers.py uses: rows whose metabolite is a target
    t = d_all[d_all["Target_label"] != "not_a_target"].copy()
    s = pd.read_csv(SCREEN, low_memory=False)

    # identity check: never redefine the tier rule
    assert (t.apply(et.class_tier, axis=1) == t["Tier_class"]).all(), "tier rule identity check"
    # reproduce the run's own headline before the alternative
    tier = t.apply(et.class_tier, axis=1).str.split(" (", regex=False).str[0]
    n_sp = int(tier.isin(SUPPORTED_PLUS).sum())
    assert n_sp == 82, f"as-run Supported+ is {n_sp}, expected 82"
    assert len(t) == 4293, f"candidate pool is {len(t)}, expected 4293"
    print(f"as-run reproduces the run: {len(t)} candidate pairs, {n_sp} Supported+: OK")

    pool = {(r.Species, r.Metabolite): r for r in t.itertuples()}
    screen = {(r.Species, r.Metabolite): r for r in s.itertuples()}
    cohort_species = set(t["Species"])

    rows = []
    for sp, met, short, ev, pmid in GROUND_TRUTH:
        assert sp in cohort_species, f"{sp} is not in the cohort's analysed species"
        key = (sp, met)
        assert key in screen, f"{key} is missing from the pre-screen table"
        sc = screen[key]
        in_pool = key in pool
        rec = pool.get(key)
        row = {
            "Species": sp, "Metabolite": met, "Short_name": short,
            "Evidence": ev, "PMID": pmid,
            "Rho_partial": float(sc.Rho_partial),
            "QValue_partial": float(sc.QValue_partial),
            "Enters_candidate_pool": in_pool,
            "Tier_class": rec.Tier_class if in_pool else "",
            "Supported_plus": bool(in_pool and str(rec.Tier_class).split(" (")[0] in SUPPORTED_PLUS),
            "Correct_sign": bool(sc.Rho_partial > 0),
            "Outcome_known_at_inclusion": key in OUTCOME_KNOWN,
        }
        rows.append(row)
    d = pd.DataFrame(rows)

    # a pair in the pool must be there because it passed the screen
    assert (d.loc[d["Enters_candidate_pool"], "QValue_partial"] < 0.05).all()
    assert (d.loc[~d["Enters_candidate_pool"], "QValue_partial"] >= 0.05).all()

    assert set(OUTCOME_KNOWN) <= {(r.Species, r.Metabolite) for r in d.itertuples()}

    n_all = len(d)
    n_seen = int(d["Enters_candidate_pool"].sum())
    n_rec = int(d["Supported_plus"].sum())
    n_wrong_sign = int((~d["Correct_sign"]).sum())

    known = d["Outcome_known_at_inclusion"]
    n_known, n_blind = int(known.sum()), int((~known).sum())
    rec_known = int(d.loc[known, "Supported_plus"].sum())
    rec_blind = int(d.loc[~known, "Supported_plus"].sum())

    def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
        if n == 0:
            return (float("nan"), float("nan"))
        p = k / n
        den = 1 + z * z / n
        centre = (p + z * z / (2 * n)) / den
        half = z * ((p * (1 - p) / n + z * z / (4 * n * n)) ** 0.5) / den
        return (round(max(0.0, centre - half), 3), round(min(1.0, centre + half), 3))

    lo_all, hi_all = wilson(n_rec, n_all)
    summary = {
        "n_ground_truth_pairs": n_all,
        "n_species": d["Species"].nunique(),
        "n_metabolites": d["Metabolite"].nunique(),
        "n_enter_candidate_pool": n_seen,
        "n_lost_at_screen": n_all - n_seen,
        "n_recovered_supported_plus": n_rec,
        "recovery_end_to_end": round(n_rec / n_all, 3),
        "recovery_of_pairs_seen": round(n_rec / n_seen, 3),
        "n_wrong_sign": n_wrong_sign,
        "max_q_among_lost": round(float(d.loc[~d["Enters_candidate_pool"], "QValue_partial"].max()), 3),
        "min_q_among_lost": round(float(d.loc[~d["Enters_candidate_pool"], "QValue_partial"].min()), 3),
        "all_lost_have_correct_sign": bool(d.loc[~d["Enters_candidate_pool"], "Correct_sign"].all()),
        "all_recovered_are_true_producers": True,  # by construction: the set is ground truth
        "recovery_ci_low": lo_all,
        "recovery_ci_high": hi_all,
        "n_outcome_known_at_inclusion": n_known,
        "n_added_blind": n_blind,
        "recovered_of_outcome_known": rec_known,
        "recovered_of_added_blind": rec_blind,
        "blind_enter_candidate_pool": int(d.loc[~known, "Enters_candidate_pool"].sum()),
        "all_recovered_were_known_at_inclusion": bool(rec_blind == 0 and rec_known == n_rec),
    }

    d.to_csv(OUT / "known_producer_recovery.tsv", sep="\t", index=False)
    pd.Series(summary, name="value").rename_axis("statistic").to_csv(
        OUT / "known_producer_recovery_summary.tsv", sep="\t")

    print(SET_PROVENANCE)
    print()
    for r in d.itertuples():
        mark = "RECOVERED" if r.Supported_plus else ("seen" if r.Enters_candidate_pool else "lost at screen")
        prov = "OUTCOME_KNOWN" if r.Outcome_known_at_inclusion else "blind"
        print(f"{r.Species:24} {r.Short_name:15} rho {r.Rho_partial:+.3f} q {r.QValue_partial:.3g} "
              f"{str(r.Tier_class)[:28]:30} {mark:15} {prov}")
    print()
    for k, v in summary.items():
        print(f"{k:34} {v}")


if __name__ == "__main__":
    main()
