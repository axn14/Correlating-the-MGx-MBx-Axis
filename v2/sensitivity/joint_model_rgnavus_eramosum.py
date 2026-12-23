"""Sensitivity (independent re-audit, 2026-12-06): rebuild of the joint R. gnavus /
E. ramosum vs tryptamine model reported in writeup/v3/03_results.md (odds ratio 4.7 per SD,
95% CI 2.8-7.9, p=3e-9, partial rho 0.32 for R. gnavus; OR 1.03, 0.66-1.62, p=0.90, rho 0.11
for E. ramosum).

This is a joint extension of writeup/v3/sensitivity_named_pairs.py's hurdle section, which
already reproduces each species' MARGINAL detection odds ratio (4.8 and 2.8) in
writeup/v3/tryptamine_hurdle.tsv. Here both species' CLR abundances (per SD) are entered
together in one logistic regression of tryptamine detection on species + the pipeline's
confounders (Age, BMI, sex, Brinkman index, alcohol, sequencing-depth proxy), and the partial
Spearman correlation among detected samples is computed for each species adjusting for the
confounders AND the other species' raw abundance.

The scripts this reuses (sensitivity_named_pairs.py, sensitivity_disease.py, fig5_worked_examples.py,
style.py) live in writeup/v3/ and writeup/v3/figures/, not v2/; this script is placed under
v2/sensitivity/ per the independent-audit plan, importing those modules by path instead of
duplicating their data-loading logic.

Out: v2/sensitivity/out/joint_rgnavus_eramosum.tsv
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm

HERE = Path(__file__).resolve().parent
V2 = HERE.parent
WRITEUP_V3 = V2.parent / "writeup" / "v3"
sys.path.insert(0, str(V2))
sys.path.insert(0, str(WRITEUP_V3))
sys.path.insert(0, str(WRITEUP_V3 / "figures"))
import sensitivity_named_pairs as NP  # noqa: E402
import sensitivity_disease as SD  # noqa: E402

SPECIES_A = "Ruminococcus_B gnavus"
SPECIES_B = "Erysipelatoclostridium ramosum"
TARGET_EXPECTED = {
    SPECIES_A: {"OR": 4.7, "lo": 2.8, "hi": 7.9, "rho": 0.32},
    SPECIES_B: {"OR": 1.03, "lo": 0.66, "hi": 1.62, "rho": 0.11},
}


def main():
    sp_c, mt_t, col, has_trpd, Z, grp = NP.design()
    assert len(sp_c) == 277

    y = mt_t["C00398_Tryptamine"]
    det = (y > y.min() + 1e-9).astype(int)

    xg = sp_c[col[SPECIES_A]]
    xe = sp_c[col[SPECIES_B]]
    zg = ((xg - xg.mean()) / xg.std()).rename("gnavus_sd")
    ze = ((xe - xe.mean()) / xe.std()).rename("ramosum_sd")
    Zs = (Z - Z.mean()) / Z.std()

    ok = Zs.notna().all(axis=1)
    X = pd.concat([zg, ze, Zs], axis=1)[ok]
    fit = sm.Logit(det[ok], sm.add_constant(X)).fit(disp=0)

    dd = ok & (det == 1)
    r_g, p_g = SD.partial_spearman(xg[dd], y[dd], pd.concat([Z, xe.rename("other_species")], axis=1)[dd])
    r_e, p_e = SD.partial_spearman(xe[dd], y[dd], pd.concat([Z, xg.rename("other_species")], axis=1)[dd])

    rows = []
    for species, term, rho, p_rho in (
        (SPECIES_A, "gnavus_sd", r_g, p_g),
        (SPECIES_B, "ramosum_sd", r_e, p_e),
    ):
        rows.append({
            "species": species,
            "n": int(ok.sum()),
            "n_detected": int(det[ok].sum()),
            "joint_OR_per_SD_clr": float(np.exp(fit.params[term])),
            "OR_95lo": float(np.exp(fit.conf_int().loc[term, 0])),
            "OR_95hi": float(np.exp(fit.conf_int().loc[term, 1])),
            "p_detection": float(fit.pvalues[term]),
            "partial_rho_detected_only": rho,
            "p_partial_rho_detected_only": p_rho,
        })
    out = pd.DataFrame(rows)
    (HERE / "out").mkdir(exist_ok=True)
    out.to_csv(HERE / "out" / "joint_rgnavus_eramosum.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(out.round(4).to_string(index=False))

    print("\nComparison against writeup/v3/03_results.md (lines ~213-215):")
    for _, row in out.iterrows():
        exp = TARGET_EXPECTED[row["species"]]
        print(f"  {row['species']}: OR {row['joint_OR_per_SD_clr']:.2f} "
              f"({row['OR_95lo']:.2f}-{row['OR_95hi']:.2f}), rho {row['partial_rho_detected_only']:.2f} "
              f"vs manuscript OR {exp['OR']} ({exp['lo']}-{exp['hi']}), rho {exp['rho']}")


if __name__ == "__main__":
    main()
