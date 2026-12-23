# v2.1 Pipeline Contracts

The authoritative description of what each notebook consumes and produces, and of the
conventions every notebook must obey. `utils.py` implements these rules; `checks.py` enforces
the ones that can be tested. If this file and a notebook disagree, the notebook is wrong.

All outputs are suffixed `_v2` and live under the **shared** `RESULTS_DIR` (`<project
root>/Results`), so they never collide with `publication`'s or `CRC_Gut_Analysis_Git`'s
outputs even though the tree is shared. `intermediate/` for pickles, `tables/` for CSVs,
`figures/<topic>/` for figures, `logs/` for run logs.

`utils.py` resolves `PROJECT_ROOT` from its own location — it lives at `<project
root>/v2/utils.py`, so the root is its parent's parent (`D:\KI Research` on the PC, `~/ki`
on the server). Set the `KI_PROJECT_ROOT` environment variable to override. `utils` warns at
import if `DATA_DIR` is missing, which is what a moved tree looks like.

Every notebook imports `utils` via `sys.path.insert(0, '.')` (run from `v2/`) — no absolute
paths. Every notebook that uses stage encoding imports it from `utils` and asserts against
it; none defines a local copy.

Run `python checks.py` before any pipeline run. `run_pipeline.py` does this and aborts on
failure.

---

## 1. Cohorts

| Cohort | Role | n (analysed) | Taxonomy | Metabolome | Staging | Confounders |
|---|---|---|---|---|---|---|
| `YACHIDA-CRC-2019` | **discovery** | 277 primary (+30 sensitivity) | shotgun, species | absolute, log10 | full TNM | Age, BMI, sex, Brinkman, alcohol |
| `SINHA_CRC_2016` | validation | 131 (89 Healthy + 42 CRC) | 16S, genus | pre-scaled | none | Age, BMI, sex |
| `Kim_adenomas_2020` | validation | 138 (102 Healthy + 36 CRC) | 16S, genus | pre-scaled | none | banded age, sex, smoking |

> **Corrected 2026-10-07.** This table previously recorded Sinha as 89 and Kim as 102 —
> the control-only counts produced by the `primary_mask()` include-list bug, which dropped
> every case from both validation cohorts. See `utils.primary_mask()` and `checks.py` A6.

`DATASET_DISCOVERY` / `DATASETS_VALIDATION` name these roles.

**`ERAWIJANTARI-GASTRIC-CANCER-2020` must never be used as a cohort.** 53 of its samples are
the same Healthy subjects as Yachida's (`Shared.w.ERAWIJANTARI_2020 == True`), so it is not
independent and would double-count controls.

**The IBD/IBS/ESRD cohorts were removed from the project (2026-10-07).**
`FRANZOSA-IBD-2019`, `iHMP-IBDMDB-2019`, `MARS-IBS-2020` and `WANG_ESRD_2020` are gone from
disk and from `DATASETS_ALL`, `COMPARISONS`, `POLYAMINE_DATASETS` and `STUDY_GROUP_MAP`.
Nothing downstream of NB01 ever used them. `DATASETS_IBD` survives as an empty list because
NB01 imports it to tag exploratory figures; that test is now always `False`.

**Absolute metabolomes** (Yachida) go through `utils.transform_metabolites`: log10(x+1),
probabilistic quotient normalisation on the metabolites detected in ≥95% of samples (61 in
Yachida), and non-detects tied at one floor per metabolite, below every detected value
(`checks.py` C6). **Errata (2026-10-20):** this replaced a sample-wise median taken over all
metabolites with non-detects as 0. With 38.8% non-detects that offset tracked each sample's
detection rate (ρ −0.92) rather than its dilution, and because Advanced CRC samples had
slightly more non-detects (39.4% vs 38.1%), every detected value in that group was shifted up
by ~0.14: 11 robust Healthy-vs-Advanced metabolites, all "elevated". After the fix (and the
cap removal below) the robust counts are Healthy vs Early 21 (6 up / 15 down), Healthy vs
Advanced 19 (7 up / 12 down), Early vs Advanced 0, and the median difference across all
metabolites is within ±0.05 for every comparison.

**Pre-scaled metabolomes** (Sinha, Kim) are detected by `utils.is_prescaled()` (any negative
value) and skip prevalence filtering and the log10/PQN transform.
Applying `log10(x+1)` to a z-score turns every value below −1 into NaN, which is what
silently voided Sinha in the earlier pipeline.

---

## 2. Group policy — the rule everything else depends on

Yachida's raw `Study.Group` values and their v2.1 treatment:

| Raw group | n | Treatment |
|---|---|---|
| `Healthy` | 127 | primary → `Healthy` |
| `Stage_0` | 27 | primary → `Early_CRC` |
| `Stage_I_II` | 69 | primary → `Early_CRC` |
| `Stage_III_IV` | 54 | primary → `Advanced_CRC` |
| `HS` ("healthy after surgery") | 30 | **sensitivity only** → `PostSurgery` |
| `MP` (multiple polypoid adenomas) | 40 | **early axis only** → `Adenoma` (§2b) |

- **Nothing is dropped at load any more (v2.2, 2026-10-26).** `EXCLUDED_STUDY_GROUPS` is
  empty. MP and Kim's `Adenoma` arm (102 samples) were dropped there until 2026-10-26; that
  removed the only pre-malignant samples in the study, which are the substrate of the
  early-detection question. They are now **loaded and quarantined** (§2b).
- **HS is loaded but quarantined** (`SENSITIVITY_GROUPS`). Those patients had colorectal
  cancer resected and are currently cancer-free: a resected gut is neither a clean control
  nor an active tumour, so pooling it either way biases the comparison. NB01b measures how
  far it sits from Healthy.
- **`PostSurgery` has no position on any ordinal scale.** `STAGE_GROUP_NUMERIC['PostSurgery']`,
  `CRC_STAGE_NUMERIC['HS']` and `STUDY_GROUP_MAP['HS']` are all `NaN`, so it cannot enter a
  trend test even if a caller forgets to mask it.

Counts: **347 loaded, 277 primary, 30 sensitivity, 150 carcinomas.** (40 adenomas make up
the rest; the primary set is unchanged to the sample by their admission — `checks.py` A3.)

Earlier pipelines were wrong in different ways: the `publication/` pipeline put HS in
Early_CRC and MP in Advanced_CRC; the first v2 run dropped HS and called MP "Adenoma".
`publication/` is unchanged and still uses the old grouping.

### Masks (the enforcement mechanism)

| Helper | Selects | Used by |
|---|---|---|
| `primary_mask(meta)` | Healthy + Early_CRC + Advanced_CRC (n=277) | every primary analysis |
| `sensitivity_mask(meta)` | PostSurgery only (n=30) | NB01b §4b, NB06 §14 |
| `early_axis_mask(meta)` | primary + Adenoma (n=317) | the early axis only (§2b) |
| `adenoma_mask(meta)` | Adenoma only (n=40) | the early axis only (§2b) |
| `crc_only_mask(meta)` | Early_CRC + Advanced_CRC (n=150) | NB05 stage 2 |
| `apply_mask(mask, *frames, meta_df=)` | filters frames **by Sample ID**, not row position | all of the above |

`primary_mask` **excludes** `NON_PRIMARY_STAGE_GROUPS` (`PostSurgery`, `Adenoma`) rather
than enumerating the primary groups, so a group that is loaded but unmapped would count as
primary. Admitting the adenoma arms therefore required giving them a real `Stage.Group`
(`MP`/`Adenoma` → `Adenoma`) that is `NaN` on the primary ordinal scale — leaving them
unmapped would have walked them into every primary analysis. `checks.py` A1 asserts the
mapping, A3 asserts the three sets partition the cohort and that the primary set is still
277.

**NB02 performs the primary split once**, so `preprocessed_data_reduced_v2.pkl` holds primary
samples under its normal keys and the sensitivity rows under `sensitivity_species` /
`sensitivity_mtb` / `sensitivity_meta`. A downstream notebook that simply loads
`transformed_species` therefore gets the correct sample set by default — the failure mode of
forgetting is absence, not contamination.

### Comparisons

| Constant | Contents |
|---|---|
| `COMPARISONS_GROUP` | Healthy vs Early_CRC, Healthy vs Advanced_CRC, Early_CRC vs Advanced_CRC |
| `COMPARISONS_SENSITIVITY` | Healthy vs PostSurgery — **its own FDR family**, never merged |
| `COMPARISONS_EARLY` | Yachida: Healthy vs Adenoma, Adenoma vs Early_CRC, Adenoma vs Advanced_CRC; Kim: Healthy vs Adenoma, Adenoma vs CRC — **its own FDR family** (§2b) |
| `COMPARISONS` (fine-grained) | Healthy vs Stage_0 / Stage_I_II / Stage_III_IV; validation cohorts: Healthy vs CRC |

## 2b. The early-detection axis (v2.2)

The primary axis asks whether a **diagnosed carcinoma** differs from a control. Its earliest
arm is already cancer, so it cannot answer an early-detection question. The early axis
admits the pre-malignant arms and asks the tumourigenesis question instead:

| Cohort | Axis | n |
|---|---|---|
| `YACHIDA-CRC-2019` (discovery) | Healthy 127 → **Adenoma 40** → Early_CRC 96 → Advanced_CRC 54 | 317 |
| `Kim_adenomas_2020` (validation) | Healthy 102 → **Adenoma 102** → CRC 36 | 240 |
| `SINHA_CRC_2016` | **no adenoma arm — not scored on this axis** | — |

`DATASETS_EARLY_AXIS` names the two cohorts that carry it. Sinha is excluded by constant,
not by convention: scoring it would return a silently empty result rather than an honest
"not measurable".

**Kim is the only external cohort with a pre-malignant arm**, so it is the only place an
early signal is falsifiable outside the discovery cohort. That is the whole reason the axis
exists. It is a question, not a result: NB05 stage 6 already measured the carcinoma-severity
version of this transfer and it **failed** (within-Yachida ρ +0.190 → Kim ρ −0.059,
permutation p = 0.33, cohort separability AUC 1.000). An early-axis result that does not
transfer is reported as such.

**Two label columns, because Kim has no staging column at all.** Yachida is ordered on
`Stage.Group` (4 levels, `EARLY_AXIS_NUMERIC`); Kim's cases are `Study.Group == "CRC"` with
`Stage.Group` `NaN`, so Kim is ordered on `Study.Group` (3 levels,
`EARLY_AXIS_NUMERIC_EVAL`, which collapses Early/Advanced onto `CRC` — the finest level Kim
can confirm). `EARLY_AXIS_GROUP_COL` records which column each cohort uses; `checks.py` A11
asserts every admitted label has an ordinal code in the column its cohort actually reads.

**Separation from the primary axis** is enforced, not documented: `Adenoma` is `NaN` in
`STAGE_GROUP_NUMERIC`, `MP` is `NaN` in `CRC_STAGE_NUMERIC` (it has no TNM stage — its raw
`Stage` column is `"-"` for all 40), `Adenoma` is in `NON_PRIMARY_STAGE_GROUPS`, and
`COMPARISONS_EARLY` shares no contrast with `COMPARISONS_GROUP` (A11). Every early-axis
comparison must involve the adenoma arm, or it belongs in another family.

**One label-blind consequence of admitting 142 more samples:** NB01's prevalence filter runs
over all loaded samples, so the surviving feature set shifts slightly and the primary
results move at the margin. The filter never sees a label, so this is not leakage — but
numbers quoted from runs before 2026-10-26 are not comparable at full precision.

### Differential abundance output — one tidy table (v2.1)

`tables/differential_abundance_v2.csv` is the DA table every downstream reader uses:

```
Dataset | Comparison | Scheme | Assay | Feature | MeanDiff | PValue | QValue
        | CliffsD | Coef_adj | QValue_adj | Agreement | Robust
```

It holds the **confounder-adjusted (`grouped`) scheme only**, and replaces the 16-file
`{ds}_{g1}_vs_{g2}_{species|metabolites}_DA_v2.csv` family. That family was two *different*
statistics sharing one filename template — Step 6's unadjusted Mann-Whitney and Step 6B's
adjusted model — so Yachida carried two answers to one question under near-identical names,
and because `Stage_0 ∪ Stage_I_II == Early_CRC` they overlap by construction. 12 of the 16
had no reader at all, and the two live readers disagreed about which was authoritative.
Both now slice this table: NB03 (`c06-top15-select`) and `ml_workbench/engine.py`.

**Source of truth (2026-10-20).** The notebooks in `v2/` are authoritative. The
`edits_nb*.py` generators had drifted from them in both directions and are retired to
`archive/generators/` (see its README for what was transplanted and why the rest was
not); `checks.py` E4 fails if one reappears in `v2/`.

Step 6's fine-grained DA is still *computed* (it feeds the volcano plots and the summary) but
is **no longer written to disk**.

**Two DA tables remain outside it, deliberately:**
`CRC_StageI_II_vs_III_IV_{species,metabolites}_DA_v2.csv` (Step 10B). That contrast excludes
`Stage_0`, whereas the grouped scheme's `Early_CRC_vs_Advanced_CRC` pools it into the early
arm — a genuinely different question, which §10B already states is reported alongside on
purpose. They keep their own names rather than being folded in under a `Scheme` value,
because a reader filtering on `Comparison` would otherwise double-count the same samples.

**There is no `analysis_results_v2.pkl`.** It had zero readers and duplicated these CSVs;
`full_corr` (all species × all metabolites) was its largest key and nothing read it.

---

## 2c. What the early axis could have detected (v2.2)

Step 6C reports **0 robust Healthy-vs-Adenoma hits in both cohorts and both assays**. A
null is a finding only if the design could have seen something, so Step 6D bounds it.
**Every statement about the adenoma arm must be read against this section**; the result
is that the null is *not* informative, and the write-up may not present it as evidence
that no early signal exists.

**Method.** One feature is perturbed at a time, every other feature keeps its observed
values, and the project's own criterion is re-run at the real multiplicity
(Mann-Whitney + BH, LinDA-adjusted, robust = both at q<0.05 in the same direction,
§4). The perturbed data keep each feature's real dispersion and zero-inflation, so no
distributional assumption enters, and the perturbation is deterministic, so there is no
Monte Carlo error. `utils.RobustDASensitivity` scores the rule through
`utils.robust_da_call`, and Step 6D asserts on real baseline data that this reproduces
`merge_da`'s `Robust` column — the analysis must bound the test that was actually used.

**Two effect models, because one does not fit every feature.**

| model | effect applied | applies to |
|---|---|---|
| `location_shift` | adenoma arm shifted to a target \|Cliff's δ\| | features not concentrated at the detection floor |
| `prevalence_shift` | *k* adenoma samples moved off the floor to the median detected value — a metabolite that newly **appears** | floor-heavy features |

Cliff's δ is a **step function** of a location shift wherever values are tied, so a
metabolite sitting mostly at the detection floor cannot be given a small δ by shifting
it at all. Such cases are reported unevaluable (`SENSITIVITY_DELTA_TOL`), never scored
at whatever δ the search reached: scoring them reported an apparent **26% "power" at
δ=0.05**, which is impossible for a near-null effect. `checks.py` D11 guards this with a
tied fixture. `N_shift_unreachable_at_min_delta` states the count per assay — 148 of 277
Yachida metabolites, which is why the prevalence model is not optional.

**Results (2026-10-27).** The reused p-values are exact (Mann-Whitney is per-feature) and
`verify_against_pipeline` re-runs the real functions on a sample of perturbed cases
each run; `N_proof_cases` records how many were proven.

| cohort / assay | n (H/A) | MDE \|δ\| at 80% | observed max \|δ\| | power there |
|---|---|---|---|---|
| Yachida species | 127 / 40 | 0.487 | 0.324 | **0.000** |
| Yachida metabolites | 127 / 40 | 0.508 | 0.328 | **0.000** |
| Kim species | 102 / 102 | 0.444 | 0.239 | **0.000** |
| Kim metabolites | 102 / 102 | 0.359 | 0.277 | **0.000** |

`Null_informative` is **False** for all four. The criterion had **zero** power at the
largest effect actually present in either cohort, so "no robust early-stage differences"
is an absence of evidence. Kim is the better-powered arm throughout despite testing more
features, because 102/102 beats 127/40: the **40-sample adenoma arm is the binding
constraint**, not the feature count. Neither cohort reaches 80% power at δ≈0.3, so no
reanalysis of these two cohorts can settle the question.

**How large a cohort would (2026-11-06).** `required_n_curve.py` subsamples the balanced
Kim arms, re-runs this whole analysis at each size and fits the scaling. It is a
**standalone script, deliberately not a notebook cell**: a cell would change NB02 and so
invalidate NB03's reuse key (~5 h plus a full reconciliation of the manuscript). It reads
NB02's pickle read-only and writes to `Results/extensions/`, which the runner does **not**
archive — unlike `Results/{tables,intermediate,figures}`. At 102 per arm it reproduces the
table above exactly (0.359, 0.444), which is its internal check.

**Superseded 2026-11-07 by `required_n_designs.py` + `test_design_identifiability.py`**,
which repeat the sweep over **ten designs, five balanced and five not** (D from 0.140 to
0.371), fit on the six smaller and predict the four largest. A balanced-only family cannot
identify an intercept, because D and per-arm n are then in one-to-one correspondence and a
power law in n and a linear-in-D model are both two-parameter curves through the same
points. Mixed designs settle it.

| target \|δ\| | metabolites (3-model range) | species |
|---|---|---|
| 0.35 | 98–110 | *not estimable* |
| 0.30 | **133–157** | *not estimable* |
| 0.25 | 192–242 | *not estimable* |
| 0.20 | 299–423 | *not estimable* |

**Metabolites:** intercept identified and small (+0.044); held-out errors 0.68%
(free-exponent), 0.75% (intercept), 3.67% (through-origin); spread 1.2× at δ=0.30. ~150 per
arm stands.

**Species:** fitted exponent in D is 0.53, i.e. about *n*<sup>−0.27</sup>, so the shallow
scaling is REAL and not a balanced-family artefact — but required n spans 147/470/5,328 at
δ=0.30 (36×) and the intercept model (+0.272) returns nothing at δ=0.25 or below. The
through-origin model gives a comfortable 147 and fails the assay outright (R² 0.13 in
sample, 17.9% out). Not a recommendation at any value.

Which functional form extrapolates best is **not settled across cohorts**: a concurrent
sweep of Yachida designs ranked the intercept model above the free-exponent one and gave
140–293 per arm for metabolites at δ=0.30. Report ranges, not winners.

**Why species scales at n^−0.28 and metabolites at n^−0.46 — SPARSITY** (2026-11-07).
Four candidates excluded, then the fifth established in both directions.

| candidate | test | result |
|---|---|---|
| balanced-design artefact | `required_n_designs.py`, mixed designs | exponents unchanged |
| the cohort | both assays, same participants and samples | differ ~2× within cohort |
| multiplicity burden | `test_multiplicity_scaling.py`, features 462→231→108 | p flat at 0.96 |
| LinDA bias correction | `test_species_scaling_cause.py`, correction off | 0.562 → 0.571 |
| **sparsity** | `test_sparsity_scaling.py`, both directions | **establishes it** |

**Sparsity** = fraction of the ANALYSED table at the transform's floor. Recoverable
exactly: multiplicative replacement ties former zeros within a ROW after CLR; the
metabolome ties non-detects within a COLUMN. The four tables then order perfectly against
their exponents (Kim species 0.504/0.56, Yachida mtb 0.382/0.77, Yachida species
0.271/0.85, Kim mtb 0.042/0.93; Spearman −1.000).

Tested within single tables, so count, assay type and taxonomic level are all held fixed:

| direction | manipulation | floor | p |
|---|---|---|---|
| REMOVE | Yachida species, least-sparse 108 features | 0.041 | 0.914 |
| REMOVE | Yachida species, most-sparse 108 features | 0.539 | 0.534 |
| INDUCE | Kim mtb, native | 0.042 | 0.943 |
| INDUCE | Kim mtb, censored to q=0.25 | 0.250 | 0.683 |
| INDUCE | Kim mtb, censored to q=0.50 | 0.501 | 0.653 |

One table split by prevalence spans the whole range four cohort-assay combinations spanned:
the sparse subset matches Kim species and the dense subset matches Kim metabolites.
Censoring and prevalence splitting are **mechanistic probes, not analyses** — no DA result
from either is used anywhere.

Likely mechanism: tied values carry no rank information, so in a sparse table extra samples
add mostly more ties and buy less. Predicts the direction, the monotonicity and the
saturation seen between 0.25 and 0.50.

**The multiplicity exclusion is GENERAL, not regime-specific** (`test_count_at_high_sparsity.py`,
2026-11-08). Censoring Kim metabolites to floor 0.50 and subsampling features *within* the
censored table — so sparsity is identical by construction, not matched after the fact —
gives p = 0.542 / 0.598 / 0.581 at 108 / 231 / 462 features. The 0.056 spread is
non-monotone and, refitting each independent draw separately, the WITHIN-arm replicate
spread reaches 0.099, so it sits inside the noise. The 2×2 is complete and no
sparsity×count interaction survives.

**Corollary for targeted panels, revised.** The exponent is indifferent to feature COUNT, so
a panel starts from a better position and needs fewer samples (cutting the metabolome to 108
features moved MDE at 102/arm from 0.359 to 0.314, exponent unchanged) — §2.15 and §4.8 are
right about that. But since sparsity DOES set the exponent, a panel of rarely-detected
compounds would be a sparse table and scale like the species assay. **Panel selection must
weight detection frequency, not only effect size.**

**Design rule, and why it is not free.** Prevalence filtering is the only lever on the
scaling (densifying moved p from 0.534 to 0.914 within one assay). Its threshold benefit is
much smaller and shrinks with sparsity: cutting 462→108 features improved MDE by 0.045 at
floor 0.04 but only 0.011 at floor 0.50. **But a discarded feature has zero power**, and the
features filtering removes are exactly the floor-heavy ones §2c's prevalence model covers —
a metabolite *newly appearing* in part of the pre-malignant group, the most plausible form
of an early-detection marker. The pipeline already filters at 15% (metabolites) / 20%
(species); filtering harder would improve every scaling property here while discarding the
candidates the early-detection question needs. Not resolvable statistically: a study
designed on the scaling argument alone would optimise away from its own research question.

**Design-factor equivalence.** (40,40) at D=0.2250 and (60,30) at D=0.2249 agree to 0.9%
(species) and 5.2% (metabolites, one noisy replicate), so D rather than per-arm n appears
to govern sensitivity and a balanced figure can be read onto an unbalanced design by
matching D. One matched pair per assay; verify before relying on it.

Unchanged caveats: everything beyond the measured range is extrapolated, multiplicity is
held at this cohort's feature count (a targeted panel needs fewer), and subsampling cannot
create heterogeneity the cohort lacks, so a multi-site prospective cohort should expect to
need more.

---

## 3. Tumour location — admissible only within cancer

`Tumor location` is `"-"` for **every** non-cancer sample (all 127 Healthy, all 30 HS, all 40
MP). On any set containing non-cancer samples, a tumour-site covariate is an exact
disease-status indicator. Measured cost of the old leak: NB05 stage-1 accuracy 0.63 → 0.39,
κ 0.48 → 0.08.

`utils.build_confounder_matrix(meta, include_tumor_location=True)` **raises `ValueError`**
unless every row is `Early_CRC` or `Advanced_CRC`. Enforced in code, not left as a convention.

| Column | Values | Use |
|---|---|---|
| `Tumor.Location.Raw` | original string | provenance |
| `Tumor.Location.Category` | NoTumor / Distal / Proximal / MultiSite / Unknown | descriptive only |
| `Tumor.Location.Site` | Rectum / Left_colon / Right_colon / MultiSite, **NaN** for non-cancer | the analysis column |
| `TumorSite_*` dummies | from `build_confounder_matrix(..., include_tumor_location=True)` | NB05 stage 2, workbench CRC scope |

Within-cancer site counts: Rectum 69, Right_colon 44, Left_colon 32, MultiSite 5.

Permitted uses: **NB05 stage 2** (Early vs Advanced, with and without site on identical
folds), **ML Workbench** in "CRC only" scope. Nowhere else. (NB04, which also used it, is
discarded.)

---

## 4. Differential abundance — two tests, agreement required

| Function | Test | Adjusted | Compositional |
|---|---|---|---|
| `differential_abundance` | Mann-Whitney U + Cliff's δ | no | no |
| `clr_lm_da` | linear model on CLR values, LinDA bias correction | **yes** | **yes** |

- **Species:** `clr_lm_da(..., already_clr=True, bias_correct=True)`.
- **Metabolites:** `clr_lm_da(..., already_clr=True, bias_correct=False)` — the metabolite
  matrix is log10, not a composition, so LinDA's mode subtraction does not apply.
- Covariates: `YACHIDA_COMPLETE_CONFOUNDERS` (Age, BMI, Gender, Brinkman.Index, Alcohol),
  complete-case. Missing covariates are **dropped, never mean-filled**: filling a covariate
  and then partialling it out understates uncertainty for exactly the samples where it was
  unknown.

### Sign conventions (fixed, relied on downstream)

| Column | `> 0` means |
|---|---|
| `MeanDiff` = mean(group2) − mean(group1) | higher in **group2** |
| `Coef` (adjusted model) | higher in **group2** |
| `CliffsD` | higher in **group1** — the **opposite** sign |

There is no `Log2FC` anywhere: the old `log2((mean2+eps)/(mean1+eps))` took a log of a ratio
of already-log/CLR-transformed (frequently negative) means and was NaN whenever a group mean
was negative.

### Robust hits

`Robust == True` ⟺ q < 0.05 in **both** tests **and** matching direction. `Agreement` labels
the alternatives: `both_q_same_dir`, `both_q_opposite_dir`, `mw_only`, `lm_only`, `neither`.
**NB03 selects targets only from `Robust == True`.** `mw_only` features are reported, never
modelled.

**Corrected 2026-11-06 — smoking is not the reason they are excluded.** This section
previously named the Brinkman index as the prime suspect, on the strength of its median
being 100 in Healthy against 196–390 in the CRC groups. A direct test does not support
that: Brinkman is heavily right-skewed with substantial overlap, and it does **not** differ
between Healthy and Advanced_CRC (*p* = 0.87, Cliff's δ = −0.015) or Healthy and Early_CRC
(*p* = 0.069). Dropping it from the model changes the robust count in
`Healthy_vs_Advanced_CRC` metabolites not at all (21 → 21).

Two things actually produce the `mw_only` class. Most of it is the **agreement requirement
itself**: fitting the compositional model with no covariates still gives 25 robust of the
28 rank-test hits in `Healthy_vs_Advanced_CRC`, and in `Healthy_vs_Early_CRC` covariates
change nothing (21 with and without). The rest is **age**, which differs between Healthy
and Advanced_CRC (*p* = 0.0023, δ = +0.287) and accounts for 3 of the 4 features that
adjustment removes there.

Smoking matters on the **early axis** instead: the Adenoma arm is the cohort's heaviest
smoking group (median Brinkman 540) and the only group differing from Healthy
(*p* = 0.0024, δ = −0.310). Removing smoking and alcohol manufactures 5 robust metabolite
hits in `Adenoma_vs_Advanced_CRC`. Any expansion of the early axis to samples lacking
smoking data would therefore be confounded; §2b's counts must not be enlarged that way.

**The two cannot be separated, and alcohol is not inert** (verified 2026-11-06). Dropping
Brinkman alone gives 1 robust hit in that contrast, dropping Alcohol alone gives 1, both
give 5 and no covariates at all gives 8 — non-additive for the same bias-correction reason
as above. Alcohol does not differ between most group pairs (*p* ≥ 0.12) but does differ
between Adenoma and Advanced_CRC (*p* = 0.0138), which is the contrast at issue, and is
marginal for Healthy vs Advanced_CRC (*p* = 0.093). An earlier revision of this section
stated that alcohol differed between no pair of groups; that was wrong.

The interpretation printed at the end of NB02's Step 6B still carries the old wording. It
is a `print()` string, so correcting it re-runs NB02 and therefore NB03 (~5 h); fix it at
the next full run rather than on its own.

---

## 5. Polyamines and proxies

`POLYAMINE_KEGG`: C00134 Putrescine, C00315 Spermidine, C00750 Spermine, C00179 Agmatine,
C01672 Cadaverine, C00077 Ornithine, C00062 Arginine.

`POLYAMINE_EC` lists **producing** reactions only. The pre-v2 map listed enzymes that
*consume* ornithine and arginine as their producers, which inverted the producer call for
those compounds. `checks.py` D1 asserts both the required producers and the forbidden
consumers. Known gap: EC 4.1.1.96 is absent from AGORA2, so spermidine producer calls rest on
2.5.1.16 alone; spermine's only producing EC (2.5.1.22) is encoded by 0.5% of AGORA2 models
and by none of the 151 modelled study species.

`POLYAMINE_PATHWAY_KEGG` excludes ornithine and arginine: their synthesis ECs appear in ~90%
of AGORA2 species and carry no pathway-membership information.

## 5b. The decarboxylation target class (v2.2) — and why target selection must not use correlation

NB03 asks, per target, whether the **species** predict that metabolite, against a label
permutation null. That question is only meaningful while the target list was chosen
**independently of how strongly species track the metabolite in this same cohort**. Choose
the strongest species–metabolite correlations as targets and the test rejects by
construction, and the `predictive` evidence source in NB08/NB09 stops being independent of
the `statistical` one — it becomes a restatement of it. `checks.py` **E14** fails if NB03
reads any within-cohort species × metabolite association table.

NB03 therefore has exactly two admissible criteria, on two different axes:

| Criterion | Axis | Source |
|---|---|---|
| robust differential abundance | **disease** (Healthy vs CRC) | `differential_abundance_v2.csv` |
| a pre-specified class | **enzyme family**, from the literature | `POLYAMINE_KEGG`, `DECARBOXYLATION_TARGET_KEGG` |

**`DECARBOXYLATION_TARGET_KEGG` — microbial amino-acid decarboxylation.** One enzyme
family, and it *subsumes* the polyamine hypothesis rather than discarding it: putrescine,
cadaverine and agmatine are themselves decarboxylation products. What the class adds is
the rest of the family and, for every member, the **substrate as well as the product** —
all 8 pairs are fully measured in Yachida:

| Substrate | → Product | Enzyme |
|---|---|---|
| Ornithine | Putrescine | ornithine decarboxylase (4.1.1.17) |
| Lysine | Cadaverine | lysine decarboxylase (4.1.1.18) |
| Arginine | Agmatine | arginine decarboxylase (4.1.1.19) |
| Tryptophan | **Tryptamine** | tryptophan decarboxylase (4.1.1.105) |
| Phenylalanine | **Phenethylamine** | aromatic-L-amino-acid decarboxylase (4.1.1.28) |
| Tyrosine | **Tyramine** | aromatic-L-amino-acid decarboxylase (4.1.1.28) |
| Histidine | **Histamine** | histidine decarboxylase (4.1.1.22) |
| Glutamate | GABA | glutamate decarboxylase (4.1.1.15) |

Plus `ARGININE_ROUTE_KEGG` = **N-acetylglutamate** (N-acetylglutamate synthase, 2.3.1.1),
the committed step of the microbial arginine route that feeds agmatine and putrescine.
Its enzyme is a transferase, so it is kept out of the decarboxylase map.

Substrate and product are both targets **on purpose**: a species that drives a
decarboxylation should deplete the substrate and elevate the product, so the pair is a
directional signature rather than a bare association.

**Spermidine and spermine are deliberately absent** — they are aminopropyl-transfer
products (2.5.1.16 / 2.5.1.22), not decarboxylations. They remain pre-specified
polyamines. `checks.py` **D10** asserts the pairing, that every EC is a decarboxylase
(4.1.1.x), that no compound is both substrate and product, and that the shared polyamine
ECs agree with `POLYAMINE_EC`.

17 of 17 class members are measured in Yachida; 9 were new targets as of 2026-10-27
(glutamate, lysine, tryptophan, histidine, histamine, tryptamine, tyramine,
phenethylamine, N-acetylglutamate), taking NB03 from 27 to 36 targets. Removing the
robust-DA cap in v2.3 (§5c) took it to 49.

### Proxies

Cohort coverage (`tables/polyamine_cohort_coverage_v2.csv`):

| Compound | Yachida | Sinha | Kim |
|---|---|---|---|
| Putrescine | direct | direct | **proxy** (N-acetylputrescine, C02714) |
| Cadaverine | direct | direct | **proxy** (N-acetyl-cadaverine, by name) |
| Spermidine | direct | — | direct |
| Ornithine / Arginine | direct | direct | direct |
| Spermine / Agmatine | direct | — | — |

Proxies are **pre-specified** (`POLYAMINE_PROXY_KEGG`, `POLYAMINE_PROXY_NAMES`), held in a
separate `polyamine_proxies` dict, and used only where the parent is unmeasured.
N-acetylation is an inactivation step, so a derivative tracks its parent loosely — every
downstream row records `Measured_as` / `Proxy_used_in`, and a replication resting on a proxy
is weaker evidence than one on the parent. Polyamines **and** their proxies are exempt from
every prevalence and variance filter.

## 5c. The trinity target set (v2.3, 2026-11-08) — fixed before any tool runs

MIMOSA2, MICOM (NB10) and MelonnPan each ask which species account for a metabolite. So
they fall under the rule in §5b: **their targets must not be chosen by how strongly species
track the metabolite in this cohort**, or agreement between the tools is built in.
`CRC_progression_top_pairs_v2.csv` and every species × metabolite correlation or SHAP table
are therefore **inadmissible** as selection inputs.

The set is the union of §5b's two admissible criteria, **uncapped**:

| Criterion | Count on the 2026-11-07 tables |
|---|---|
| `Robust == True` metabolites, Yachida, Healthy vs Early_CRC or Healthy vs Advanced_CRC (NB02) | 33 |
| pre-specified class: `DECARBOXYLATION_TARGET_KEGG` ∪ `POLYAMINE_KEGG`, measured in Yachida | 19 |
| **union (3 in both)** | **49** |

- **NB03 uses the same set.** Its 8-elevated + 7-depleted cap per comparison was removed in
  v2.3 (`select_robust_balanced`, `n_up`/`n_down` now default to `None`). The cap had left 13
  of the 33 robust metabolites without the `predictive` source; NB03 goes from 36 to 49 targets.
  `N_PERM = max(1000, 20 × targets)` is unchanged at 1,000.
- **The count is recomputed from each run's own `differential_abundance_v2.csv`.** The 49 is
  what the 2026-11-07 tables give. The clean baseline may move a borderline `Robust` call;
  whatever it gives is the set, and it is not edited by hand afterwards.
- **Scope:** Yachida only. It is the one cohort with paired shotgun species, a measured
  metabolome and HUMAnN gene families, so all three tools can run there.

### The agreement rule, written down before the results

A (species, metabolite) pair counts as **trinity-supported** when at least **2 of the 3**
tools call that species a contributor, with the **same sign**:
- MIMOSA2: a contribution share (`var_shares`) in the direction of the metabolite's DA.
- MICOM: abundance-weighted net secretion (product) or uptake (substrate), in a sample-level
  association with stage of the same sign.
- MelonnPan: a nonzero elastic-net weight, **counted only for metabolites MelonnPan predicts
  well** (training Spearman reported per metabolite; a poorly predicted metabolite contributes
  no MelonnPan calls rather than negative ones).

A tool that cannot model a pair (no AGORA2 model, compound absent from MIMOSA2's network,
metabolite not well predicted) is **not available** for it, never a vote against.
`N_Sources_Available` states the ceiling per row, as in §8.

**Capability layers, reported alongside but not voting:** reference-genome BGC calls
(GECCO sweep, antiSMASH on hits; the species' published genome, not the patients' strains)
and the gene-family attribution in `v2/genes/`. They answer whether the organism *can* make
the compound. The trinity answers whether its abundance *accounts for* the compound here.

> **SUPERSEDED 2026-11-11 by §5d** before any of the three tools produced a result. The
> 2-of-3 rule counted MICOM and MIMOSA2 as independent although both read the same AGORA2
> reconstructions, and called MelonnPan (an elastic-net regressor) "mechanistic". Kept here
> as the record of what was pre-registered and why it was withdrawn.

## 5d. Evidence classes (v2.4, 2026-11-11) — what "conclusive" means

**Why this replaces the source count.** NB09 counts sources, and the sources are not
independent. On the 2026-11-08 clean run (`20261108T133844Z_1720a81`) all 8 `Strong` pairs are
N-acetylglutamate (5), N-acetylhistamine (C05135, 2) and tryptamine (1), and the tryptamine
pair (*E. ramosum*) is `Strong` with **no genomic evidence at all**: NB03 prediction and MOFA
co-loading (two readings of the same Yachida association) plus genus-level 16S replication.
*R. gnavus*, whose tryptamine-decarboxylase reads `v2/genes/` finds in 378 of 616 samples, is
`Moderate`, because its *genus* did not replicate -- and that sample-level genetic evidence is
counted nowhere. A tier that rewards correlated layers and ignores the most direct evidence
is not a measure of confidence.

**The rule.** Every source belongs to one **independence class**. A class supports a pair
when any member does; a class counts **once** however many members it has.

| Class | Members | What support means | Available when |
|---|---|---|---|
| **O** observational | NB03 `predictive` (`evidence_tools.predictive_support`, unchanged); MOFA same-sign co-loading; MelonnPan (predictive benchmark, §5d-iii) | the species co-varies with the metabolite in Yachida | as each member defines it |
| **R** reference potential | AGORA2 `genomic_producer`, `genomic_capability` (both base-rate gated, §7); MIMOSA2 contribution share in the DA direction; MICOM exchange *present* in the taxon's model | the reference genome can make or export it | the species has an AGORA2 model / is in MIMOSA2's network |
| **G** sample-level genetic | `v2/genes/` UniRef90 gene families attributed to the species, for a curated **producing** enzyme of the target | attributed reads > 0 in **≥ 10% of Yachida samples** and **≥ 10 samples** | the target has a curated producing enzyme (`target_clusters.tsv` ∪ `curated_clusters.tsv`) |
| **M** contextual mechanism | MICOM **forced secretion**: per-taxon net export with FVA *minimum* > solver tolerance, at the chosen α (§8), certified gap ≤ 1% | forced in **≥ 20% of the samples containing the taxon**, ≥ 10 such samples, **and** the forced-export base rate among capable taxa ≤ 0.2 (the §7 gate) | the taxon has a model and the target passes the export gate (§5d-ii) |
| **X** external replication | Erawijantari 2020 (shotgun, same CE-TOFMS platform), the 53 subjects shared with Yachida **excluded**; NB02's CLR + partial Spearman with the same confounders | same sign, BH q < 0.05 within the replication family | species and metabolite (matched by KEGG ID) both measured there |

A class whose members all say "not available" is unavailable, never a vote against. A
**contradiction** -- X significant with the opposite sign -- is recorded and blocks the top
tier.

**Tiers** (each label carries `n_classes_available`, as `tier` does now):

| Tier | Rule |
|---|---|
| `Conclusive` | ≥ 3 classes support, **at least one of G or M**, no contradiction, target confounder-attributable and export-gated |
| `Supported` | 2 classes support, at least one of them not O |
| `Single-class` | exactly 1 class supports and it is not O |
| `Observational only` | only O supports |
| `Unsupported` | none |

### 5d-i. What no longer votes
- **Genus-level replication** (Sinha, Kim; 16S, other metabolomics platforms) cannot support a
  species claim. It is reported as `Ecological_consistency` (unchanged columns, renamed role).
- **NB02 association** still nominates pairs and still never counts (§8).

### 5d-ii. Target gates (from the registry, `v2/targets/`)
- **Label:** each of the 49 targets is `stage_associated` (one of the 33 robust DA) or
  `a_priori_class` (the 16 class-only members). Every output table carries it.
- **Export gate:** a target with no AGORA2 exchange reaction in any cohort species has no
  modelled microbial export route; classes R (MICOM part) and M are unavailable for it, and it
  is flagged `attribution_requires_lysis`.
- **Origin flag:** `microbial_only` / `host_and_microbial` / `host_dominant`, from human-enzyme
  membership of the target's biosynthesis in KEGG/HMDB. An annotation reported beside every
  tier, not a correction. N-acetylhistamine (C05135, confirmed: Yachida's label is
  "4-(beta-acetylaminoethyl)imidazole"), N-acetylglutamate and the polyamines are flagged
  explicitly.

### 5d-iii. MelonnPan and MIMOSA2 — dropped (user decision, 2026-11-11)
MelonnPan is an elastic-net regressor (class O) and MIMOSA2 reads reference reconstructions
(class R). Under the class rule each class counts once, and both classes are already
populated (NB03 for O; AGORA2 capability and MICOM presence for R), so neither tool could
change a tier except where its class was otherwise absent. They needed R, MIMOSA2's
reference data and taxonomy matching on an overdrawn allocation, and were **dropped before
running**. `v2/benchmark/` is kept unrun as the record. The word "mechanistic" belongs to
class M alone.

### 5d-iv. Fixed before
These thresholds are written down before any MIMOSA2, MelonnPan, Erawijantari or MICOM-batch
output exists. The only MICOM output at this date is the 8-sample solver check
(`v2/micom/out/solver_check_*`), which covers four probe compounds and no FVA. The
`Conclusive` count is whatever the rule gives; it is not edited afterwards.

### 5d-v. Class G for the stage-associated targets (v2.5, 2026-11-13)
**Why.** Under v2.4, class G was available only for targets with a curated producing enzyme,
which in practice meant the a-priori class targets. It was unavailable for all 30
stage-associated targets, so "no class-G support" there is a coverage gap, not a negative
result. This amendment closes the gap. It is written, and `v2/genes/stage_enzymes.tsv` is
committed, **before any read of these enzymes is counted**. The only stage-target outputs
already seen are classes O, R, M and X (run `20261112T100147Z_fb7bf68`).

1. **Producing enzymes (stage-associated targets).** An EC produces target T if, in at least
   one of the 1,440 AGORA2 reconstructions, a reaction annotated with that complete EC can
   net-produce T in an allowed direction (positive coefficient and upper bound > 0, or
   negative coefficient and lower bound < 0). Exchange, demand, sink and transport reactions
   and partial ECs are excluded (`v2/genes/stage_enzymes.py`). KEGG was rejected because its
   links carry no direction. This route is EC-only: there is no curated Swiss-Prot arm for
   these enzymes, so the HUMAnN EC-map blind spot (`v2/genes/README.md`) applies unmitigated.
   The a-priori targets keep their curated lists unchanged.
2. **Base-rate gate on G, all targets.** Council D7 (§7) says a source counts toward a tier
   only where its base rate is ≤ `utils.EVIDENCE_MAX_BASE_RATE` = 0.2; v2.4 never applied this
   to G. From v2.5 the class-G base rate of a target is the fraction of uniquely matched GTDB
   species that meet the G read threshold. Where it exceeds 0.2, G is **available but not
   supporting** for every species on that target, and the raw call is kept
   (`gene_level_raw_support`, `gene_level_base_rate`). At v2.4 every gated target had a G base
   rate ≤ 0.18, so this changes no existing call; it exists for ubiquitous enzymes such as
   aminotransferases and peptidases.
3. Read thresholds, taxonomy matching and the tier rule are unchanged (§5d).
4. Targets with no producing EC in AGORA2 (11 of the 28 with a KEGG id) stay unavailable for
   G. That is reported as a finding about the reference, never as a negative.

### 5d-vi. Calibration of the tier rule and of class X (v2.6, 2026-11-13)
**Why.** A *Microbiome* reviewer will ask two things the tiers alone cannot answer:
1. How many Supported links would the rule produce if the classes agreed only by chance?
2. Was Erawijantari (n = 42) ever able to replicate the stage-associated pairs?

Both analyses are written down here **before either is run**. They read only the finished
run `20261112T100147Z_fb7bf68`. Neither changes a tier. Code is in `v2/calibration/`.

1. **Class-agreement null (`class_null.py`).**
   - Input: the target pairs of `final_evidence_classes_v2.csv`.
   - Held fixed: class O, every gate (export gate, confounder attribution) and every
     availability flag.
   - Within each target metabolite, each non-O class is permuted independently across the
     pairs where it is available:
     - R: its member columns, moved as one block;
     - G: support;
     - M: support;
     - X: the Erawijantari (ρ, q) values. Support and contradiction are then recomputed
       against the row's own Yachida sign, by the rule of
       `replication/erawijantari_species.py`.
   - Tiers come from `evidence_tools.class_tier` itself. The script first asserts that an
     identity "permutation" reproduces every observed `Tier_class`.
   - B = 1,000, seed 20261113.
   - Statistics: the counts of Supported-or-better and of Conclusive pairs, overall and per
     `Target_label`.
   - Reported: the observed count, null mean, null 2.5–97.5 % interval, empirical
     p = (1 + #{null ≥ obs}) / (1 + B), and the expected false share = null mean / observed.
2. **Replication power (`replication_power.py`).**
   - Family: the 3,535 X-available pairs, as in the original BH step.
   - Truth: ρ_true = m × Yachida `Rho_partial` for every pair, with m ∈ {1.0, 0.75, 0.5}
     (none, moderate and strong winner's-curse shrinkage). All three are reported; none is
     chosen after the fact.
   - Each replicate draws the Fisher z of every pair as
     N(atanh ρ_true, 1.06 / (n − k − 3)), with n = 42 and k = 5 covariates (Bonett–Wright
     variance for Spearman). The p-value comes from t with n − 2 − k df, as in
     `utils.partial_spearman_grid`. BH is applied across the family.
   - Support: same sign and q < 0.05.
   - Pairs are drawn independently. That leaves the expected count unbiased but understates
     its spread; this is stated wherever it is used.
   - B = 1,000, seed 20261113.
   - Reported: expected vs observed supported counts among the O-supported, X-available pairs,
     per `Target_label` and per metabolite.
   - **Verdict rule, fixed now:**
     - If the observed stage-associated count lies at or above the 2.5th percentile of its
       expectation at m = 0.5, the stage shortfall is attributed to **power**.
     - If it lies below that percentile even at m = 0.5, the stage pairs replicate **less than
       their own effect sizes predict**, which points to cohort-specific or inflated Yachida
       associations. It is reported as that.

### 5d-vii. MelonnPan and MIMOSA2 as a benchmark (v2.7, 2026-11-17)
**Why.** Amir asked on 15 July 2026 for a comparison with MIMOSA2 and MelonnPan ("every
reviewer will ask"). §5d-iii dropped them as evidence sources, because each falls in a class
that is already populated, and that stays true: **neither tool changes a tier.** They are run
here as a benchmark, reported in the supplement. This design is written before either tool has
been installed or run. Code is in `v2/benchmark/`; it runs on Dardel with `cray-R/4.4.0`.

1. **Data, both tools.**
   - The Yachida primary set (n = 277) and the registry's targets.
   - MIMOSA2 needs KEGG identifiers, so it covers only the 45 targets that have one.
2. **MelonnPan** (biobakery/melonnpan, `melonnpan.train`, package defaults):
   - alpha grid 0.05 to 0.95, 10-fold internal CV, `lambda.1se`, Spearman, BH, q < 0.05, seed
     1234;
   - predictors: relative abundances of the 500 filtered species, closed over those 500
     (default rank-based inverse-normal transform);
   - response: the PQN-normalised log10 metabolite values the pipeline uses, with
     `no.transform.metab = TRUE`;
   - outputs: per-target cross-validated Spearman ρ and q, and the weight matrix.
3. **MIMOSA2** (borenstein-lab/MIMOSA2 v2.0.0, commit `581b307`), `manualAGORA` mode:
   - The published tool accepts only 16S inputs or KEGG gene profiles, and KEGG reference data
     require a licence. Species are therefore supplied directly as AGORA2 models, using the
     MICOM mapping (`micom/out/cohort_species_agora2.tsv`, `in_agora2`). Abundances are relative
     abundances from the same table, summed per model.
   - Per-model networks are written by `benchmark/mimosa2_networks.py` from the 1,440 AGORA2
     JSON reconstructions:
     - one edge per (product, reactant) pair of every reaction, with exchange, demand and sink
       reactions excluded;
     - each metabolite named `<KEGG id>[<compartment>]` where annotated, otherwise its AGORA id;
     - `Rev = 1` where lb < 0 < ub; a reaction that can only run in reverse is written in the
       direction it can run.
   - Metabolites are supplied as `<KEGG id>[e]` with the same PQN log10 values;
     `rankBased = TRUE`.
   - Outputs: per-target model fit and per-species contribution shares (`var_shares`).
   - Methods will state this adaptation.
4. **Comparisons, fixed now.**
   - **B1 Prediction.** Count the targets MelonnPan predicts (q < 0.05) against the targets with
     class-O predictive support. Report the Spearman correlation, across targets, between
     MelonnPan's CV ρ and NB03's nested AUC.
   - **B2 Species shortlists.** For each target, compare the species each tool names with our
     candidate pairs and with our Supported-or-better links. Report overlap counts and Jaccard
     per target and overall.
     - MelonnPan names a species when its weight is positive.
     - MIMOSA2 names a species when its contribution share is ≥ 0.05 for a target it fits
       with q < 0.1.
   - **B3 Independent confirmation.** Among pairs where class X (and separately class G) is
     available, compare the replication (support) rate of pairs a tool names with pairs it does
     not. Use Fisher's exact test and report the odds ratio. This asks whether a tool's calls
     carry information that independent evidence confirms.
   - **B4 Positive controls.** Does each tool name *R. gnavus* for tryptamine and phenethylamine,
     and *V. atypica* for putrescine?
5. **Reporting.** All of the above are descriptive. If a tool fails to run on these data, that
   is reported with the error, not worked around after the fact.

### 5d-viii. The base-rate gate on every source, and what X's base rate is (v2.8, 2026-12-18)

**This amendment followed the results.** It was decided on 18 December 2026, after the run
`20261112T100147Z_fb7bf68`, its class null (§5d-vi) and the 16 December critical review
(`writeup/v3/critical_review_2026-12-16.md`, item A1) had all been read. It is not a rule fixed
in advance, and the manuscript says so where it reports the primary count.

**What the run did.** §7 (council D7) lets a source count toward a tier only where its base
rate is ≤ `utils.EVIDENCE_MAX_BASE_RATE` = 0.2. The run applied that per target to classes R, G
and M. It gave MOFA co-loading one metabolome-wide rate (0.135), so that member was never
withheld (disclosed in v3). It did not gate class X at all (not disclosed in v3). The
predictive member was not gated either; its per-target call rate never exceeds 0.19, so a gate
would withhold nothing.

**Decision (owner, 2026-12-18; option B of the revision plan, Phase 1).** It replaces the
1 December decision to keep the as-run count as primary.
1. **Primary tiers apply the 0.2 gate per target to every source**, MOFA co-loading and
   class X included. Run `20261112T100147Z_fb7bf68` then gives 13 Supported-or-better links
   (4 stage-associated, 0 Conclusive) against a chance expectation of 5.01 (95 % 2 to 9),
   p = 0.001.
2. **The as-run count is reported beside it as the implementation's result:** 82
   Supported-or-better and 1 Conclusive, against 45.05 (36 to 54).
3. **X's base rate is its significance rate.** That is the fraction of a target's X-available
   pairs with Erawijantari BH q < 0.05, whatever the sign. There are two reasons:
   - The gate discounts a source that is uninformative for a target because it calls most of
     that target's candidates. For X the evidence *is* sign agreement with Yachida, so gating
     on the support rate (same sign and q < 0.05) would withhold a target partly because it
     replicates.
   - The significance rate is invariant under the within-target permutation of §5d-vi, so the
     null applies one gate in every draw.
4. **The gated targets.** Two targets cross 0.2, and both readings give each the same rate:
   - putrescine: 0.282, n = 252;
   - glutamate: 0.414, n = 215.

   The tiers on the observed table are therefore identical under both readings.
5. **Declared sensitivity analyses**, each reported with its own null. Each line gives the
   gated sources, the Supported-or-better count with the stage-associated count in
   parentheses, then the chance expectation and p.
   - X on its support rate, alone: 36 (7), expected 44.43, p 0.975.
   - X on its support rate, with MOFA: 13 (4), expected 6.01, p 0.005. Under this reading the
     support rate is recomputed and gated per draw.
   - X alone, significance rate: 36 (7), expected 17.64, p 0.001.
   - MOFA alone: 18 (4), expected 6.53, p 0.001.
   - Class O with its two members pooled: 8 (1), expected 2.77, p 0.007.
   - Pooled O with X: 5 (1). On the significance rate it is expected 1.90, p 0.033; on the
     support rate, expected 2.24, p 0.060.

**Code and checks.** The script is `v2/sensitivity/base_rate_gate_uniform.py`, with B = 1,000
and seed 20261113 as in §5d-vi. Before any output is written, it asserts:
- the tier identity check;
- that the as-run rule reproduces `calibration/out/class_null_summary.tsv`;
- that both X readings withhold the same targets on the observed table;
- that the significance-rate gate is unchanged in every draw.

Outputs: `v2/sensitivity/out/base_rate_gate_uniform_{summary,links}.tsv`. `writeup/v3/
verify_numbers.py` re-tiers the run independently and checks 36, 18, 13 and 8 and the gated X
targets, then checks that the script's summary agrees with it.

---

## 6. Notebook contracts

### NB01 `01_preprocessing.ipynb`
**Reads** `Data/*.tsv`. **Writes** `intermediate/preprocessed_data_v2.pkl` (< 200 MB,
asserted), `tables/polyamine_cohort_coverage_v2.csv`, QC/DA figures.
Pickle keys: `transformed_species`, `transformed_mtb`, `filtered_species`, `filtered_mtb`,
`harmonized_meta`, `polyamine_columns`, `polyamine_proxies`, `mtb_kegg_map`,
`da_results_spc`, `da_results_mtb`, `mtb_prescaled`, `mtb_normalisation`, `excluded_study_groups`,
`sensitivity_groups`, `stage_group_order`, `sensitivity_stage_groups`, `datasets`,
`dataset_discovery`, `datasets_validation`.
All 3 cohorts, 307 Yachida rows (MP already dropped). Asserts every metabolite matrix is
finite and that every polyamine/proxy column survives filtering.

### NB01b `01b_yachida_significant_features.ipynb`
**Reads** NB01's pickle. **Writes** `tables/YACHIDA_v2_significant_*.csv`,
`tables/YACHIDA_v2_sensitivity_healthy_vs_postsurgery_{species,metabolites}.csv`,
`intermediate/yachida_significant_subset_v2.pkl`.
3 primary comparisons plus the Healthy-vs-PostSurgery sensitivity analysis in **its own FDR
family**. The downstream subset is primary-only (asserted). Gate: q<0.05 **and**
|Cliff's δ| > 0.33 — a rank-based effect size, because `MeanDiff` in CLR/log10 space rarely
exceeds 0.7 and the old `|MeanDiff| > 1.0` gate silently zeroed every comparison.

### NB02 `02_analysis.ipynb`
**Reads** NB01's pickle. **Writes** `intermediate/preprocessed_data_reduced_v2.pkl`
and tables:
`differential_abundance_v2.csv` (tidy; `Robust`/`Agreement`/`*_adj`; replaces the
per-comparison `{ds}_{g1}_vs_{g2}_{species|metabolites}_DA_v2.csv` family),
`da_robust_hit_summary_v2.csv`,
`early_axis_differential_abundance_v2.csv` + `early_axis_hit_summary_v2.csv` (Step 6C, the
early-detection axis — **its own FDR family**, §2b; both early-axis cohorts required),
`early_axis_power_curve_v2.csv` + `early_axis_power_summary_v2.csv` (Step 6D, §2c — what the
early axis could have detected; both effect models required),
`{ds}_polyamine_partial_correlations_v2.csv`,
`consistent_polyamine_correlations_genus_v2.csv`, `{ds}_genus_polyamine_correlations_v2.csv`,
`polyamine_DA_summary_v2.csv`, `replication_genus_metabolome_v2.csv`, plus progression and
network tables.
**Performs the three-way split** (primary / adenoma / sensitivity, v2.2): the primary
samples sit under the normal keys, the pre-malignant arm under `adenoma_species` /
`adenoma_mtb` / `adenoma_meta`, PostSurgery under `sensitivity_*`. Feature reduction:
top-500 species by variance, computed on **primary samples only**, so neither off-axis arm
influences which features the pipeline keeps; the adenoma and sensitivity tables are then
put on that same basis. **Metabolites are not capped** — every metabolite surviving NB01's
label-blind prevalence filter is kept (Yachida 279, Sinha 530, Kim 462; asserted).
**Errata (2026-10-20):** a `MAX_MTB_REDUCED=150` variance cap used to apply here. It was the
only filter on the pre-scaled Sinha/Kim metabolomes (discarding ~70%), it left only 15/113 and
24/152 of the compounds identity-matched to Yachida, and it removed most of the robust
early-stage signal. `full_corr` and the binary-stage correlations also lost their 200-species /
500-metabolite caps and two contaminations: species significant against polyamines on the same
data topped up into a "top-variance" set, and forced polyamine inclusion.
Partial correlations adjust for the full confounder set and are **NB09's SHAP-independent
candidate pool**. They are computed by `utils.partial_spearman_grid`, which reproduces
`pingouin.partial_corr(method="spearman")` exactly (`checks.py` C7; on the real data max
|Δr| 1e-15) in one matrix product instead of one call per pair — the old loop's
`except Exception: continue` dropped any pair that raised without a trace. Covariates are
per cohort (`utils.COHORT_CONFOUNDERS`): Yachida age, BMI, sex, Brinkman index, alcohol;
Sinha age, BMI, sex; Kim age, sex, smoking (Kim was adjusted for age and sex only before
2026-10-20, because Yachida's list was applied to every cohort).

Cross-cohort replication is **genus level** (species names cannot match between shotgun and
16S), from `utils.genus_clr_table`, and runs at two scopes:
- **Metabolome-wide** (`replication_genus_metabolome_v2.csv`, `utils.genus_metabolite_replication`,
  `checks.py` C9): every Yachida genus × metabolite Spearman association at q < 0.05 is
  re-tested in each validation cohort where it is **measurable** — the compound matched by
  identity (KEGG ∪ HMDB intersection) and the genus present. Pairs that cannot be measured are
  reported as `Not_measurable_*`, never as failed replications; validation q-values are BH
  over the measurable discovery hits; every row carries `Replication_tier`. A pair significant
  in a validation cohort with the opposite sign is `Contradicted`, not replicated.
- **Polyamine-targeted** (`consistent_polyamine_correlations_genus_v2.csv`): metabolites
  matched by **KEGG parent** compound; `Same_direction` requires sign agreement.

### NB03 `03_ml_benchmarking.ipynb`
**Reads** the reduced pickle + NB02's grouped DA tables. **Writes**
`tables/ml_benchmark_dysregulated_metabolites_v2.csv`,
`tables/polyamine_producer_candidates_v2.csv`, `intermediate/ml_results_v2.pkl`,
`logs/nb03_progress_v2.txt`.
Targets: **every** `Robust == True` metabolite (no cap since v2.3; it was ≤ 8 elevated + 7
depleted per comparison) **plus** the pre-specified class, which is the §5c trinity set: 49 on
the 2026-11-07 tables. Protocol: nested CV for `AUC_nested`; fixed-parameter permutation
test for `Perm_pvalue` → BH `Perm_qvalue` (the p-value refers to `AUC_fixed`, not
`AUC_nested`); signed OOF SHAP with `Direction` and bootstrap rank CIs. **Sequential
p-values** (Besag–Clifford, `utils.sequential_permutation_p`, `checks.py` C11): a target
stops at its 10th exceedance (p = 10/L), otherwise runs to `N_PERM` = max(1000, 20 × targets)
(`NB03_N_PERM` overrides the cap) and p = (x + 1)/(`N_PERM` + 1); `N_perm`,
`Perm_exceedances` and `Perm_stopped_early` record what each target used. **Errata:** a fixed
100 permutations floored p at 1/101 and q near m/101, so with 14 targets a rejection needed at
least three of them at the floor. No oversampling (a median split is balanced by construction). Minority
class < 20 → skipped and logged. Verifies the tumour-location guard is live.

**Species given confounders (2026-10-20).** Features are the species only; each target is
the OLS residual of the metabolite on Age, BMI, sex, Brinkman index and alcohol
(`utils.residualise_on_confounders`, `checks.py` C10), split at its median. **Errata:** the
confounders used to be features, so the label permutation tested "target independent of
species *and* confounders" — the confounders alone predict putrescine's split at AUC 0.67 —
and a significant p said nothing about the species. Calibration on the real Yachida species
and confounders, 100 synthetic targets that depend on the confounders only (a valid test
rejects ~5%): the old test rejected **100%** (mean AUC 0.81); the residualised target
rejects **6.0%** (continuous target) and **5.0%** (zero-inflated, 60% at the floor), mean
AUC 0.49, p-values slightly conservative. Residualising the *species* instead is invalid
(99% rejection): a zero-abundance sample's residual is a linear function of the confounders,
and the trees recover it. `R2_confounders`, `AUC_confounders_raw` (confounders alone, raw
split) and `AUC_confounders_adjusted` (confounders alone, adjusted split; ≈ 0.5 unless
confounding is nonlinear) are reported per target. Confounders are imputed once from the
confounders alone (§7).

**Target built on all samples: measured, not changed (2026-12-18, critical review B4,
revision plan Phase 2.3).** As run, the residualising OLS and the median split are fitted on
all 277 samples before nested CV, so every outer test fold helps set the label. The run is
not changed; the size of the effect is measured by `v2/sensitivity/nb03_infold_residualisation.py`,
which refits both on each outer training fold, holding the outer partition, the search and the
XGBoost settings as run, and refits the confounder-only model the same way. Before reporting it
asserts that the inputs match the run's table, that its label function given all samples
reproduces the run's label, and that its per-fold routine reproduces `nested_cv_auc`. The
run's AUC is not reproducible on other hardware (mean |gap| 0.011, max 0.041; "A run on
different hardware is a new run"), so the as-run arm is recomputed on the same machine and the
in-fold AUC is compared with it. Measured on the 47 targets (2,188 s, inputs digest
`ee46c380ee09`): AUC change (in-fold minus as-run) mean -0.003, median -0.004, range -0.080
(Ala-Ala) to +0.044 (Lys), mean |change| 0.020; 21 rise and 26 fall. The 8 confounder-
unattributable targets are the same set under all three versions (published, as-run here,
in-fold). The permutation test and SHAP are not refitted. Read: no systematic optimism, but
single-target AUCs move by more than the hardware gap. Outputs:
`v2/sensitivity/out/nb03_infold_residualisation{,_summary}.tsv` and `.log`. `writeup/v3/
verify_numbers.py` recomputes every figure quoted in Methods, Results and Limitations from
the per-target table and ties its run AUCs to the published benchmark table.

**Known-producer recovery (2026-12-19, critical review A5, revision plan Phase 2.4).** The
standard's detection sensitivity is bounded against a ground-truth set fixed before the rates
were computed: a pair is admitted only where a primary paper demonstrates the organism itself
making the metabolite (purified enzyme, knockout, defined culture or isotope tracing) and the
species is among the 497 analysed. No reviews, no congeners, no genome-only inference. Eight
pairs, four species, seven metabolites; sources with PMIDs in
`writeup/v3/plans/known_producer_recovery_2026-12-19.md`. Script
`v2/sensitivity/known_producer_recovery.py` asserts the tier identity check and reproduces the
run (4,293 pairs, 82 Supported+) before computing anything. Measured: 3 of 8 recovered end to
end; 3 of the 5 that pass the candidate screen; 3 lost at the screen (q 0.11, 0.16, 0.47), all
with the expected positive sign. All 3 recovered pairs survive the base-rate gate and are among
the 13 it leaves. One pair has the wrong sign: *E. coli* with agmatine, rho -0.21 at q 0.009,
although the organism decarboxylates arginine to agmatine. **Owner decision, 19 Dec 2026 (task
#57): report both rates with the two stages stated separately**, since reporting only 3/8
charges the standard for the screen and only 3/5 hides the screen's misses. Outputs:
`v2/sensitivity/out/known_producer_recovery{,_summary}.tsv`.

> **Amendment 2026-12-20 (post hoc correction; the rule text above is left as written).**
> "Among the 497 analysed" is wrong: 497 was the species count of the final evidence table,
> and the analysed set is 500 species. The script (`v2/sensitivity/known_producer_recovery.py`,
> `cohort_species = set(t["Species"])`) has always required the species to appear in the
> candidate pool (460 species), which is stricter than membership of the 500. The manuscript
> now states the rule as the species being "among the 500 analysed and appears in the candidate
> pool". No pair's inclusion changes: all eight admitted species are in the candidate pool and
> the 500, and the three excluded for absence (*M. morganii*, *C. sporogenes*, *L. brevis*) are
> not among the 500 either.

**Selection bias in the set, found and disclosed the same day (19 Dec 2026).** The set was
built after the results existed, and three of the eight pairs had already been examined in
this project, so their tier was known when they were admitted (`OUTCOME_KNOWN` in the script:
*R. gnavus* with tryptamine and with phenethylamine, from the plan's established table, and
*E. faecalis* with tyramine, from the Phase 0b review earlier the same session). Split by that
flag: **3 of 3 recovered among the pairs whose outcome was known, 0 of 5 among those added
blind** (of which only 2 reach the standard at all). The headline 3/8 is therefore carried
entirely by the known subset. The split is confounded, since the known pairs are well known
partly because their effects are large (rho 0.62, 0.61, 0.22), but that confounding is the
selection bias rather than a defence against it. The rule adopted: **report both subsets and
state in Results that the set was assembled after the results**; the rate is a loose upper
bound on sensitivity, not a measure of it. Wilson 95% interval for 3/8 is 14% to 69%. With
eight pairs these rates do not estimate the method's power, and the set is biased towards
culturable, well-studied organisms. The *E. coli* agmatine counter-example does not depend on
the denominator and is unaffected by any of this.

### NB04 — discarded (2026-10-20)
`04_mp_trajectory.ipynb` was superseded (its subject, the MP arm, is excluded) and its
planned replacement `04_crc_stage_tumour_site.ipynb` was never built; neither exists. Tumour
site as a covariate lives in NB05 stage 2 (CRC-only, with and without site on identical
folds), stage trends in NB02, and the guard demonstration is `checks.py` B2. No notebook
reads an `nb04_*` table.

### NB05 `05_two_stage_model.ipynb`
**Reads** the reduced pickle, `ml_results_v2.pkl`, and the raw TSVs: stage 3 with the
default exclusions, stage 6 with `exclude={}`. Transfer features come from **unfiltered**
species tables through `utils.transfer_genus_features` (`checks.py` C8).
**Writes** `tables/nb05_stage2_early_vs_advanced_v2.csv`,
`tables/nb05_external_transfer_v2.csv`, `tables/nb05_severity_transfer_v2.csv`,
`tables/two_stage_model_results_v2.csv`, `tables/two_stage_shap_<polyamine>_v2.csv`,
`figures/ml/nb05_external_transfer_roc_v2.png`,
`figures/ml/nb05_severity_transfer_v2.png`.
Stage 1 Healthy vs CRC (no site). Stage 2 Early vs Advanced (site allowed; with/without
compared on identical folds). **Stage 3 external transfer**: a genus-level model trained on
Yachida only, applied unchanged to Sinha and Kim, AUC with a 2000-sample bootstrap CI, an
exact one-sided Mann–Whitney p against chance, a presence/absence sensitivity model, and the
within-Yachida CV AUC as the ceiling. Features: genus basis prevalent in Yachida and merely
present in the target (`shared_genera` on unfiltered tables), Yachida proportions below the
target's detection limit set to zero, one shared CLR zero-replacement value, per-cohort
standardisation (label-blind). **Errata (2026-10-20):** the first version chose the basis on
NB01's prevalence-filtered target table — the held-out cohort helped choose the features (Sinha
37 genera instead of 59) — and gave each cohort its own CLR delta although shotgun Yachida had
5–12% zeros on the basis against the targets' 55–84%. Corrected results: Yachida → Sinha AUC
0.655 (p = 0.002; presence-only 0.567); Yachida → Kim AUC 0.452 (p = 0.80, does not transfer). Stage 4 asks whether stage probabilities add anything
to metabolite prediction. Stage 5 is per-polyamine SHAP attribution. Leaf notebook — nothing
downstream reads it.

#### Stage 6 — cross-cohort severity transfer (the one opt-in analysis)

The **only** place in the pipeline where the adenoma groups appear. It re-admits Yachida `MP`
(n=40) and Kim `Adenoma` (n=102) via `exclude={}` passed to **both** `load_all_datasets` and
`harmonize_metadata` — passing it to only the first is silently undone by the second.
`STAGE_GROUP_MAP` is untouched, so the primary set stays n=277 and checks A1/A7 still pass.
Labels come from `SEVERITY_TRAIN_MAP` (4-level, Yachida) and `SEVERITY_EVAL_MAP` (3-level,
cross-cohort), which are **separate constants** from the primary stage encoding.

**What it can and cannot test.** Neither validation cohort has a staging column — Sinha's
`Study.Group` is a bare `0`/`1`, Kim's is `Control`/`Adenoma`/`Carcinoma`. TNM stage is
therefore **unfalsifiable outside Yachida**, and no notebook may claim to predict it there.
3-level severity (Healthy → Adenoma → Carcinoma) is the finest axis Kim can confirm. Sinha
has no adenoma arm and is **not** scored for severity at all.

**Direction and scope.** Yachida → Kim only. Shared genera, measured at runtime (prevalent
in Yachida's labelled training samples, present in the target): stage 3 Yachida ∩ Sinha = 59,
Yachida ∩ Kim = 398; stage 6 (adenomas admitted) Yachida ∩ Kim = 397. The earlier figures of
60 and 408 were not reproduced by any code path and are withdrawn. This is **single-direction external validation, not
LODO**: only Yachida has an adenoma-plus-carcinoma gradient, so holding it out leaves no
staged training data. Binary LODO across all three cohorts is stage 3.

**Reported with negative controls**, because a transfer number is not interpretable without
them: a 999-permutation label null with a p-value (was 20 permutations under an "exceeds
every permutation" rule, whose p floor is 1/21), and a cohort-separability AUC measured on the
harmonised features **before** per-cohort standardisation (after it, cross-validated cohort
membership anti-learns and the AUC is meaningless — the first run reported 0.130). Current
result: within-Yachida ρ +0.190, transferred to Kim ρ −0.059, permutation p = 0.33 — the
severity gradient **does not transfer**; separability AUC 1.000, so shotgun and 16S remain
perfectly distinguishable on these genera even after detection harmonisation. Class cut-points come from
the **training** score distribution; step-wise AUROCs (Control-vs-Adenoma and
Adenoma-vs-Carcinoma) are reported **separately**, as a pooled number hides which step fails.

### NB06 `06_multiomics_factors.ipynb`
**Reads** the reduced pickle. **Writes** `tables/mofa_factor_stage_association_v2.csv`,
`tables/mofa_factor_loadings_v2.csv` (**every** factor × **every** feature — a hard
requirement for NB08/NB09), `tables/mofa_factor_scores_v2.csv`,
`tables/mofa_postsurgery_projection_v2.csv`.
**Single-group** MOFA+: per-stage groups would centre away the between-stage differences the
stage test looks for, which is what the earlier pipeline did. Fitted on primary samples only;
factor sign canonicalised so **higher = more advanced disease**. PostSurgery is **projected
afterwards**, never used in fitting, so comparing it against the axes is not circular.
Undetected metabolites → `NaN` via NB02's `undetected_mtb` mask, for MOFA+'s native
missing-value handling.
**No silent substitute (2026-10-20).** Every factor table carries `Method`, and the output
contract requires `MOFA+` on every row. A failed MOFA+ fit fails NB06; the PCA fallback runs
only with `KI_ALLOW_PCA_FALLBACK=1`, writes `Method = PCA`, and NB08/NB09 refuse it.
**Errata:** the fallback used to run on *any* exception and write the same `mofa_*` tables
with nothing recording the method, which NB08/NB09 would have read as MOFA evidence.

### NB07 `07_mediation.ipynb`
Markdown only — documents why mediation is excluded: circular mediator selection, a
hardcoded 0/1 treatment contrast against an unscaled exposure, and cross-sectional data that
cannot order cause and effect.

### NB08 `08_pathway_analysis.ipynb`
> **STATUS (2026-10-20) — the design below is NOT what executes.** The executed NB08 is the
> polyamine-era evidence notebook: it writes the `r1_*`, `r3_*`, `r4_*`, `r5_*` and `r8_*`
> tables but **not** `pair_evidence_nb08_v2.csv`, which only the retired `edits_nb08b.py`
> produced (not applicable as written; see `archive/generators/README.md`). The schema below
> is the design target for the NB08 rebuild as the metabolome-wide evidence assembler. Until
> then, do not cite `pair_evidence_nb08_v2.csv` or its columns.

**Reads** the reduced pickle, `ml_results_v2.pkl`, MOFA tables, NB02 partial correlations and
replication, and optionally NB10's MICOM pairs.
**Primary output: `tables/pair_evidence_nb08_v2.csv`** — one row per (species, polyamine),
**read by NB09**. Also `r1_agora2_producer_enrichment_v2.csv`,
`r1_agora2_enrichment_test_v2.csv`, `r3_scfa_polyamine_enrichment_v2.csv`, and the
supplementary `r4_*`, `r5_*`, `r8_*` tables.

`pair_evidence_nb08_v2.csv` schema (candidate pool = partial correlation q<0.05, both signs):

| Column | Meaning |
|---|---|
| `Species`, `Genus`, `Polyamine`, `KEGG_parent`, `Metabolite`, `Measured_as` | identity |
| `Rho_partial`, `QValue_partial`, `PValue_partial`, `Covariates` | NB02 statistical anchor |
| `Candidate_producer` | `Rho_partial > 0` |
| `Mean_SHAP_OOF`, `Mean_SHAP_signed`, `SHAP_dir_rho`, `Direction`, `Rank`, `Rank_stable`, `Model_AUC_nested`, `Model_perm_q` | NB03 |
| `Evidence_predictive` | positive-direction SHAP **and** `Model_perm_q < 0.05` |
| `AGORA2_encodes_enzyme` (True/False/**None**), `AGORA2_model_available` | AGORA2 |
| `Evidence_genomic` | `AGORA2_encodes_enzyme is True` |
| `MICOM_flux_rho`, `MICOM_flux_q`, `MICOM_status` (`computed`/`pending`/`not_modelled`) | NB10 |
| `Evidence_mechanistic` | MICOM q<0.05 and rho>0 |
| `Replication_n_cohorts`, `Replication_mean_rho`, `Replication_same_direction`, `Replication_cohorts`, `Replication_proxy_used` | NB02, genus level |
| `Evidence_replication` | `Replication_same_direction` |
| `Polyamine_stage_rho/q`, `Species_stage_rho/q` | NB04 |
| `SCFA_producer`, `Is_Fusobacterium` | context |
| `Evidence_count`, `Evidence_sources`, `Tier` | NB08's 4-source count |

R1's enzyme evidence is **tri-state**: `True`/`False` only where AGORA2 has a reconstruction;
`None` means no evidence either way and is excluded from the enrichment test rather than
counted as a negative. The SCFA guild is **EC-defined** (`utils.SCFA_EC`), not a curated genus
list drawn from this cohort's own SHAP output. R4/R5/R8 are **supplementary descriptive
indices** and contribute no evidence column.

### NB09 `09_pathway_network.ipynb`
**Reads** `pair_evidence_nb08_v2.csv` (**required** — raises if absent and never recomputes
it), plus the reduced pickle and MOFA loadings.
**Writes** `tables/final_evidence_synthesis_metabolome_v2.csv` (**primary**),
`tables/final_evidence_synthesis_v2.csv` (the polyamine *slice* of it),
`tables/d_glasso_partial_correlation_edges_v2.csv`, Module B/C/G tables,
`figures/pathway_network/*` (including `final_evidence_synthesis_heatmap_v2.png`).

Adds the one source NB08 cannot compute — **MOFA+ same-sign co-loading** (|weight| > 0.10;
NB06's loadings are not an NB08 input) — then counts **six declared sources** and applies
pre-declared tiers: `Strong` ≥ 3 supporting, `Moderate` = 2, `Weak` = 1, `Statistical only`
= 0. The statistical association is **not** counted; it is how a pair was nominated, so
counting it would give every row a free point.

**Same sign is required**, not merely a shared factor: opposite signs mean the two features
move *against* each other, which does not corroborate a positive association.

**Source F faces the same base-rate gate as every other source** (`EVIDENCE_MAX_BASE_RATE`
= 0.20). Measured 2026-10-27: co-loading supports 2,480 of 18,858 available pairs, a base
rate of **0.132**, so it counts. Had it exceeded the gate the call would still be reported
and simply not counted — how the producer call is already treated (informative for 1 of 7
compounds). `checks.py` E15 fails if the gate is removed.

**Every tier carries its ceiling.** `evidence_tools.tier` prints the number of sources
*available* for that pair, because `Weak (1/1)` and `Weak (1/4)` are different claims — the
pre-v2.2 synthesis reported `Weak (1/3)` for rows whose attainable maximum was 2.
`mechanistic` (MICOM) is `pending` for every row, so **no pair in this run can exceed 5 of
6**; the most available for any pair is 4. Results: **8 pairs reach 3 supporting sources**
(tryptamine–*Erysipelatoclostridium ramosum*; N-acetylglutamate across five species; the
imidazole pair), 136 reach 2.

**One computation, two views.** NB09 is now the *only* place the final tier is assigned.
Until v2.2 it scored three sources over the seven polyamines alone, with a genomic source
built on `utils.species_encodes_enzyme` — which silently means curated producing ECs where
`POLYAMINE_EC` has an entry and "any reaction indexed under this compound" everywhere else.
NB08 separates those into `genomic_producer` and `genomic_capability`. Keeping both would
leave two different answers to one question under near-identical filenames, the failure §2
records for the retired per-comparison DA family, so the polyamine table is now **derived as
a slice** of the metabolome-wide one. Its candidate pool therefore comes from the
**metabolome-wide** partial-correlation family (138,500 tests), which is stricter than the
polyamine-only family the v2.1 table used; `benchmark/compare_frameworks.py` reads it by the
v2.1 column names, which are preserved. `checks.py` E15 fails if the synthesis re-derives a
source NB08 owns, or stops reading the assembler.
GLASSO edges use a **Westfall–Young max-T** permutation FWER test (per-edge BH on a precision
matrix was structurally unable to reach significance). A GLASSO fit that is not numerically
sound (non-finite CV scores, penalty at the grid edge, non-convergence) fails NB09; skipping
Module D is opt-in (`KI_ALLOW_GLASSO_SKIP=1`), because the empty edge table a skip writes
would otherwise read as "no edges".

### NB10 `10_micom_flux.ipynb` *(separate run — see §8)*

---

## 7. Conventions that apply everywhere

- **FDR:** `utils.FDR_THRESHOLD = 0.05`, Benjamini-Hochberg. One family per table;
  `bh_family()` corrects several p-columns jointly and emits `Q_<col>`.
- **Missing coverage is never negative evidence.** `None`/`NaN` means "not assessable".
- **No live network calls.** AGORA2 enzyme evidence comes from the local index
  `Data/reference/agora2_species_ec_index.json`, an input built once from
  `Data/micom/agora2_extracted/` by `python tools/build_agora2_index.py` (28 s, 1,439
  species) with a sidecar recording the source fingerprint (`checks.py` D5). Notebooks only
  load it; the runner hashes it as a shared input.
- **One figure theme.** Every notebook that draws calls `viz.apply_theme()` and nothing
  else restyles (`checks.py` E10): DejaVu Sans, bundled with matplotlib, for text and
  mathtext; TrueType (Type 42) fonts in PDF/PS so figure text stays editable; a glyph
  missing from the font is an error (E11). Seaborn's style alone resolved to system Arial on
  Windows, which has no subscript digits ("−log₁₀" rendered as boxes) and cannot be
  redistributed.
- **One figure writer.** Every figure goes through `viz.save_figure` (`checks.py` E12): a
  300-dpi PNG plus a vector PDF twin with no CreationDate, so two renders are byte-identical.
  The output contract requires the PDF twin of every declared PNG and rejects any PDF that
  embeds Type 3 fonts. Before 2026-10-20, 42 call sites wrote 150-dpi PNG only.
- **Imputation never sees a target or a held-out fold.** Where confounders are model
  features (NB05), their imputation is a pipeline step refit per CV fold. Where they adjust
  a target (NB03), they are imputed once from the confounders alone — no target, no species
  — so no label information can enter the folds. Targets are never imputed — rows with a
  missing target are dropped.
- **Genus matching** uses `utils.normalise_genus_name` (strips GTDB `_A` suffixes) and
  `utils.genus_clr_table`, shared by NB02's replication and NB05's transfer model so the two
  cannot drift apart.
- **Cross-cohort genus features: fix the basis BEFORE the CLR.** Any model spanning cohorts
  must pick its genera with `utils.shared_genera()` and build every cohort's table with
  `utils.genus_clr_table(..., genera=shared)`. CLR divides by the geometric mean of the
  columns present, so CLR-ing each cohort on its own genus set and intersecting the columns
  *afterwards* leaves the cohorts on different scales — Yachida's reference spans its own
  prevalent genera, Kim's ~409 — which biases the transfer systematically. NB05 stage 3 did
  exactly that before v2.1. With `genera=` the prevalence filter is skipped and absent
  genera become zero columns, so every cohort returns identical columns in identical order
  (scikit-learn indexes features positionally).
  `shared_genera()` is deliberately **asymmetric**: prevalence is applied to the *training*
  cohort only, and targets are intersected on mere *presence*. Thresholding the target would
  let held-out data choose the model's features; presence is a property of that cohort's
  assay coverage, not of its outcome.
- **Compute (revised 2026-10-18 — the analysis server is no longer available).** Execution
  moved to the local Windows workstation: **8 physical cores / 16 logical** (Ryzen 7 6800H),
  **31.2 GB RAM**, Python 3.12.10 in `.venv`. The former 1500 MiB / 2-core slice no longer
  applies, and `run_pipeline.sh` is superseded by `run_pipeline.py` because bash is not
  available as the execution host.
  Two of the old constraints are **kept, on their own merits** — they were never purely
  concessions to the small slice:
  - `max_bin=64` for XGBoost. With n=277 primary samples, 256 bins cannot be populated
    meaningfully; 64 is justified by sample size and is ~3× faster per fit.
  - `n_jobs=1` on any estimator fitted *inside* an already-parallel loop
    (`ml_workbench/engine.py`, `run_cv_auc_cached`). This prevents oversubscription at any
    core count, not just two.

  What changes is the **outer** parallelism and the thread budget. BLAS threads multiply with
  joblib workers, so 8 × 8 = 64 threads would thrash 8 cores. `run_pipeline.py` therefore sets
  the thread environment **per notebook**: NB03, the only notebook that parallelises at the
  joblib level, gets `OMP_NUM_THREADS=1` and spends the cores on workers via `KI_N_JOBS=8`;
  every other notebook receives the cores through BLAS (`OMP_NUM_THREADS=8`).
  Resume rule: `run_pipeline.py` reuses a notebook's previous result only if it succeeded
  from the same source, under the same result-affecting profile (`NB03_N_PERM`,
  `NB03_N_ITER`, `NB03_MAX_TARGETS`), **and finished after every upstream notebook's latest
  run** — so a re-run of NB02 always forces NB03 onward to recompute. `--smoke` runs a
  shake-out profile (NB03 capped to 3 targets, `N_ITER=2`, `N_PERM=19`) and writes
  `Results/SMOKE_RUN.txt`; a full run recomputes everything and deletes the marker.
  `GraphicalLassoCV`'s `n_jobs=1` was a 1500 MiB concession and may rise now.

---

## 8. MICOM (NB10) — decoupled run

**Runs outside the pipeline, in the editor.** `run_pipeline.py` never executes NB10; micom
and its solvers are pinned separately in `requirements-micom.txt`, outside the pipeline lock,
and `run_micom.sh` (a bash runner for the retired server) still refuses to start. Every run
switch is in NB10's first code cell (`RUN_BATCH`, off by default; `N_THREADS`, from CPU count
and free memory; `KEEP_MODELS`, on by default).

**No consumer yet.** NB08 as executed does not read NB10's tables, so the `mechanistic`
source stays `pending` until the NB08 rebuild, whatever NB10 produces. After that rebuild,
re-run NB08 and NB09 once NB10 has finished.

### Attainable evidence ceiling — read this before interpreting any `Tier`

> **2026-11-11: superseded by §5d (evidence classes).** The text below describes the source
> count NB09 used up to run `20261108T133844Z_1720a81`, which actually declares six sources;
> the "three sources" ceiling was already stale. Tiers from that run are reported as the old
> rule's output, not as confidence.

**As executed today, NB09 counts three sources** — NB03 SHAP, AGORA2 enzyme evidence and
MOFA co-loading. AGORA2 counts only where informative, which among the polyamines is spermine
alone (and no modelled species encodes its producing EC), so for every other polyamine the
attainable maximum is **2 of 3** and `Strong (3/3)` is **unreachable**. `N_Sources_Available`
states the ceiling per row. MOFA co-loading still counts although the integrity review
measured it firing near its chance rate (council item C11, open). The five-source design
below applies after the NB08 rebuild.

The five-source design (§7):

| Source | State |
|---|---|
| `predictive` (NB03 SHAP) | available |
| `replication` (NB02, genus level) | available |
| MOFA same-sign co-loading (NB09) | available (C11: base rate not yet gated) |
| `genomic` (AGORA2) | available for 151 of 500 reduced species; counted only where its base rate ≤ 0.2 |
| `mechanistic` (MICOM, NB10) | **pending** until the decoupled batch runs |

State the ceiling alongside any table or figure that carries a `Tier`.

### AGORA2 genomic evidence (re-enabled 2026-10-21)

Disabled 2026-10-07 because building the index (a 1.8 GB scan) overloaded the old 2-core
server; every lookup returned `None`, so NB08 R1/R3, NB09 Modules B/G and synthesis Source B
were empty. Re-enabled once that server was retired, with the build moved out of the pipeline
(see §7).
- **Match rule** (`utils.agora2_species_id`): the exact GTDB name first, then — only if
  exactly one model agrees — the name with GTDB placeholder suffixes (`_A`, `_B`, …) dropped.
  Of the 500 reduced Yachida species, **124 match exactly and 27 after suffix normalisation;
  349 have no model** and carry no genomic evidence (`None`, never `False`).
- **What it means:** the species' draft reconstruction contains a reaction with a producing EC
  for the compound. Reconstructions include gap-filled reactions, so this is **capability, not
  production**.
- **Base rates** (`r1_agora2_base_rates_v2.csv`; fraction of the 151 modelled species encoding
  a producing EC): arginine 0.974, ornithine 0.901, putrescine 0.874, agmatine 0.702,
  cadaverine 0.623, spermidine 0.576, spermine 0.000. For six of seven polyamines nearly every
  modelled species "encodes" the enzyme, so the call cannot single out a producer. Rule
  (pre-declared, council D7): a source counts toward a tier only where its base rate is
  ≤ `utils.EVIDENCE_MAX_BASE_RATE` = 0.2; the raw call is kept in the table either way
  (`Source_B_AGORA2_Support`, `_Base_rate`, `_Counted`).

Inputs: `Data/micom/agora2_gtdb_species.qza` (GTDB-native, so Yachida's names match without
renaming; pre-extracted to `Data/micom/agora2_extracted/`), `Data/micom/western_diet_gut.csv`
and the reduced pickle. NB10 builds its own community models in
`intermediate/micom_v2/models_agora2/` (277 samples, ~28 GB, ~10 h with 2 workers) and
refuses to reuse a model set whose per-sample taxon counts differ from the current abundance
table, or whose pickles are missing. Median abundance coverage is **64.6%** (73 of 277
samples below 50%).

The older pre-built set in `Data/micom/models_agora2/` (347 models, built 2026-09-18) is
**not used**: it came from an earlier abundance table (coverage differs in all 277 primary
samples, taxon counts in 91). It was documented here as a read-only input
(`MODELS_ARE_PREBUILT`), but that logic lived only in the retired generator and never reached
the notebook. Leave it in place; nothing reads or deletes it.

Outputs: `intermediate/micom_v2/` checkpoints (manifest, models, tradeoff sweep, smoke result,
batch chunks with the parameters they were solved with, and the samples micom could not
solve), `tables/nb10_micom_sample_coverage_v2.csv`, `tables/nb10_micom_community_flux_v2.csv`
(per sample and polyamine: net community exchange and abundance-weighted taxon secretion and
uptake), `tables/nb10_micom_species_flux_pairs_v2.csv` (per species and polyamine, with the
coverage sensitivity in the `*_cov_ok` columns).

What micom does to the data, encoded once in `micom_tools.py` and tested by `checks.py` D8:
taxon ids come back rewritten (`Dialister hominis` → `Dialister_hominis`) and are mapped back;
a taxon's flux is per gram of that taxon, so its contribution to the lumen is abundance × flux
(the lumen balance holds only in that form, and NB10 asserts it); `grow()` silently drops a
sample whose solve failed, which NB10 records and leaves out rather than reading as zero.
E13 requires presolve on every solve and forbids local copies of these rules.

Fixes relative to the earlier MICOM attempts (publication NB09 and the Git notebook):

| Earlier problem | NB10 |
|---|---|
| AGORA103, ~42% abundance coverage | AGORA2 GTDB (64.6% median) |
| GTDB strains collapsed to NCBI binomials and summed | no collapsing; a taxon matches exactly or is reported unmatched |
| tradeoff hardcoded at 0.5 | chosen by a `tradeoff` sweep on 10 coverage-passing pilot samples split 4/3/3 by group: the largest tradeoff at which the most taxa grow (0.5); value and sweep saved |
| `strategy="none"` → non-unique fluxes reaching 98+ | `strategy="pFBA"` |
| growth rates discarded; fluxes ≥ 80 deleted | growth rates kept; extreme fluxes flagged, never deleted |
| statistics on positive fluxes only (so the check was true by construction) | all solved samples, zeros included |
| equal-abundance control silently reused the weighted models | no equal-abundance control in NB10 yet |
| HS→Early, MP→Advanced grouping | v2.1 groups |
| diet-file duplicates ignored | identical duplicates dropped and listed; conflicting ones raise |
| hand-patched `community.py` | stock `micom` with OSQP/HiGHS from pip, pinned in `requirements-micom.txt` |

Fixed in the 2026-10-23 debugging pass, each of which had stopped a run or would have
corrupted its result without an error:

| Fault | Fix |
|---|---|
| numeric sample ids (pickle) joined to string ids (micom): merge error, or all-zero flux on reindex | ids are strings throughout |
| tradeoff sweep without presolve: one pilot sample unsolved after 22 h | every solve presolves (E13) |
| tradeoff picked as the first tie (0.1) on a pilot with 7 of 10 samples below 50% coverage | `micom_tools.choose_tradeoff` (D8), coverage-passing pilot |
| micom's rewritten taxon ids would never join NB08's species names | mapped back; an unmapped id raises |
| taxon fluxes summed per gram of each taxon; "community export" summed incompatible units | abundance-weighted; lumen balance asserted |
| solves micom dropped read as zero production | recorded, retried, left out |
| resumed chunks overwrote earlier chunk files; cached results reused whatever parameters made them | unique chunk names; parameters recorded and checked |
| models deleted after every batch (a 10 h rebuild for any re-run) | kept unless `KEEP_MODELS = False` |
| smoke gate counted the diet's own polyamine supply as "exchanges present" | reports secreting taxa per compound and asserts the lumen balance |
| micom returned infeasible tradeoff/pFBA solutions without an error (zero growth, hundreds of spurious exchanges, unbalanced lumen); they were the only source of putrescine and spermidine "secretion" | every sample checked (`micom_tools.solution_quality`, D8): community growth > 0 and the lumen balanced over all metabolites; a failing sample is recorded with the reason and left out |

**Open before the full batch (2026-10-23).** Measured on 12 samples with the batch's exact
settings (tradeoff 0.5, pFBA, presolve, the open-source HiGHS + OSQP hybrid solver):

- **5 of 12 samples end infeasible** at the pFBA step. Looser growth tolerances (1e-3) do not
  help; the same samples solve validly without pFBA (`strategy="none"`, whose fluxes are not
  unique), so the failure is that step under this solver, not the community models. micom
  recommends a commercial QP solver (Gurobi, free for academic use, or CPLEX).
- **No taxon secretes putrescine or spermidine** in any of the 7 valid solutions: the diet file
  supplies both at 1.0 mmol/gDW/h (about 7× most nutrients) and every community takes them up.
  Ornithine is secreted (24 species across 7 samples), arginine by 4; agmatine, spermine and
  cadaverine are never exchanged. With putrescine and spermidine removed from the diet, the
  one sample that solved showed secretion of both, but 3 of 4 samples became infeasible.

So the full batch as configured would exclude roughly 40% of samples and give no species-level
evidence for putrescine or spermidine. The solver and the diet are decisions to take first;
NB10 stops after its smoke gate until `RUN_BATCH` is set.

**The diet decision is taken (2026-11-08). See `v2/micom/README.md`.** `diet_screen.py`
characterises all 327 cohort species as single AGORA2 models in about four minutes, which is
where a medium question belongs; the three findings are:

- `western_diet_gut.csv` lists glucose as `EX_glc_e`, which **0 of 1,439 AGORA2 models carry**
  (1,326 carry `EX_glc_D(e)`). A medium is a dictionary lookup, so the largest carbon source in
  the file has been supplying nothing, silently, in every run so far. Seven further lines
  (long-chain fatty acids, AMP, adenosylcobalamin, Fe(III)-dicitrate) reach no model either,
  which is AGORA2's coverage rather than an error. Measured consequence, added below: fixing it
  changes community growth by a median 0.03%, so the bug was real and cost these models no
  growth — the communities were not carbon-limited and pFBA routed around the missing sugar.
- Putrescine and spermidine cannot be withdrawn: **64 and 172 of 315 cohort species respectively
  stop growing without them**, which is the whole explanation of the 3-of-4 infeasibility seen
  on 2026-10-23 and is a property of the medium, not the solver. They can be *reduced*: both are
  biomass precursors, growth saturates far below the diet's value, and the worst sample's
  abundance-weighted community demand is 1.005e-04 (putrescine) and 1.568e-03 (spermidine). The
  new file supplies twice those, a factor of 4,974 and 319 less, with no taxon losing growth.
- **12 species cannot grow on this medium at all** and 142 of 277 samples contain one. They do
  not cause infeasibility — `Community.cooperative_tradeoff` uses `min_growth=0.0` and bounds a
  fraction of the *community* rate — but their flux is absent from those samples. They carry a
  median 0.11% of abundance, so `gut_diet_v2.csv` leaves them alone and names what each is
  missing (`out/diet_gaps_nongrowing.tsv`) as a separate, deliberate decision.

`v2/micom/gut_diet_v2.csv` is `western_diet_gut.csv` with exactly those three id/flux changes and
nothing else, each recorded in its header. Repoint `DIET_FILE` at it (and read it with
`comment='#'`); `BATCH_PARAMS['diet_sha256']` changes, which correctly refuses to mix old and new
chunks.

**The solver decision is unchanged, and now measured rather than assumed (2026-11-08).**
`diet_screen.py --community 8` built 8 real community models and ran micom's own `grow` on each
under both media at the batch's settings. The prior recorded here — that the glucose fix was a
candidate cure, because a carbon-starved community has a near-zero growth maximum — **is
refuted**, and by its own mechanism: restoring glucose moves community growth by a median of
0.03% (max 2.4%), so these communities were never carbon-limited and the growth maximum was never
near zero.

- **Validity agrees on 8 of 8 samples.** Both media: 8/8 returned a solution, 7/8 passed
  `micom_tools.solution_quality`, median community growth 2.0516 vs 2.0502 /h. The *same* sample
  fails under both. The paired join is what establishes this; the equal 7/8 margin on its own is
  consistent with the opposite reading, and a marginal 7/8 has a Wilson interval of [0.53, 0.98].
- **That failure is numerical, not biological.** 0 of the sample's 45 taxa grow, at exactly zero,
  while every other sample has every taxon growing; none of its taxa is one of the 12 that cannot
  grow alone; and `max_balance_residual` is 18.3 (new) and 62.5 (old) against a 1e-6 tolerance —
  micom returning an infeasible point without raising, exactly what D8 exists to catch. Its
  largest lumen fluxes run through AGORA2's drug-metabolism exchanges with zero growth produced.
- **The rate is not revised.** 1 of 8 here is 12.5% and the 2026-10-23 figure was 5 of 12 (42%);
  the Wilson interval contains the old rate, so these do not conflict and n=8 does not refine it.
  This run identifies the failure mode, not its frequency. The ~40% exclusion above still stands
  as the batch's expected cost under HiGHS + OSQP.

So **a Gurobi academic licence (or any QP that is not OSQP) remains the open decision**, and it is
now the *only* one blocking the batch.

**Dropping the failures instead: the bias risk is bounded and small (2026-11-08).** The alternative
to a new solver is to run the batch and exclude whatever fails, which is safe only if the dropout is
independent of stage. `dropout_risk.py` measures that without needing a working QP, on all 277
primary samples.

- **The premise holds.** Modelled taxon count — the obvious driver of QP size — tracks the stage
  axis: ρ +0.145 (p 0.016, q 0.080 over five drivers), and **adjusted ρ +0.169, adj-q 0.026** for
  Age/BMI/Brinkman/Alcohol/sex. Medians 47 → 49 → 49.5 taxa across Healthy → Early → Advanced.
  Shannon is borderline in the same direction (adj-q 0.062); evenness, AGORA2 coverage and max
  abundance are flat (q ≥ 0.58).
- **The consequence does not clear the noise.** Under the worst case — failure perfectly monotone in
  a driver, so the 115 hardest samples are exactly those lost — the retained cohort is 42.0% Healthy
  / 35.8% Early / 22.2% Advanced against 45.8 / 34.7 / 19.5 overall. The 95% band from dropping 115
  **at random, 2,000 times**, is 40.7–50.6 / 29.6–39.5 / 15.4–23.5. Every driver-led scenario, both
  directions, falls inside it, as does the Healthy-to-Advanced taxon gap (3.0 against a null band of
  −1.0 to 6.0). A single random draw moves Healthy by ~5 points unaided, which is why the null is a
  distribution here.
- **The one observed failure points away from size.** Sample 10091 sits at the 25th percentile of
  the 8 for reactions (74,676) and taxa (45); the two largest models in the draw (113,354 and
  110,510 reactions) solved cleanly. Its only distinguishing property is evenness — the driver that
  tracks stage least. n=1, so indicative only.

**Therefore the justification for the solver is POWER, not validity.** The worst case retains
68/58/36 against 127/96/54, and a per-taxon secretion analysis with BH over hundreds of taxa feels
that. A free academic licence is still the right call, but any write-up that defends it by appealing
to confounding would overstate this evidence. Two limits stay on the record: the point estimates
move consistently (Healthy down, Advanced up) under both richness and Shannon, so "inside the band"
means undetectable at n=277 rather than absent; and whether MICOM's *reported* fluxes scale with
taxon count is untested (p > 0.4 on 7 valid samples, which is close to no information).

**What the diet fix does buy, which is not feasibility (2026-11-08).** Over the 7 samples valid
under both media, cutting the two polyamines changed only the two compounds whose supply changed:
putrescine goes from 1 sample with a secretor to **7 of 7** (1 → 4 distinct taxa) and spermidine
from 0 to **3 of 7** (0 → 2 taxa), while ornithine (7 → 7 samples, 27 → 28 taxa), GABA (2 → 2),
agmatine (0 → 0) and cadaverine (0 → 0) are unmoved — the specificity control that makes the first
two readable. Under the old medium this cohort would have been reported as showing no putrescine
production in 6 of 7 samples and none of spermidine anywhere, which is the wrong answer to the
question the batch exists to ask. The signal is detectable rather than large (a single taxon at
0.0002–0.11 mmol/gDW/h in 6 of the 7) and n=7, so the taxa named in
`out/community_secretion_valid.tsv` demonstrate that the measurement works and are not a cohort
finding. Note that `community_check.tsv`'s raw 14 → 23 spermidine count spans all 8 samples and
every old-medium secretor in it sits in the invalid one; the valid-only table is the one to quote.

The smoke gate solves one sample exactly as the batch does (measured 7–9 min and ~1.3–1.6 GB
per sample) and prints a batch-time estimate. Coverage < 0.5 is flagged and left out of the
sensitivity test (`*_cov_ok` columns).

---

## 9. ML Workbench (`ml_workbench/`)

`ENGINE_VERSION = 4` (invalidates the older fold cache). Scope selector: `All (Healthy+CRC)`
or `CRC only`. The `tumour_location` feature group exists **only** in CRC-only scope, with a
rectum/left/right subgroup filter that disables runs where a class has < 20 samples. A
`PostSurgery` toggle (off by default) only ever *scores* those samples, never trains on them.
Candidate targets come from the robust-hit tables, not a nominal-p screen.

> This last rule was **documented but not implemented** until v2.1:
> `candidate_targets()` read the fine-grained *unadjusted* DA family and screened on
> `PValue < 0.05`, while NB03 used the confounder-adjusted `Robust` flag — so the two
> disagreed about which statistics were authoritative on the same cohort. Both now slice
> `differential_abundance_v2.csv` and screen on `Robust`. Keep `ENGINE_VERSION` here and in
> `engine.py` in step; it was 2 in code while this file said 3, so the fold cache was not
> being invalidated as documented.

---

## 10. Pre-flight checks (`checks.py`)

| Group | Asserts |
|---|---|
| **A** group policy | MP excluded, HS quarantined, PostSurgery NaN on every ordinal scale, exact counts (307/277/30/150), primary ∪ sensitivity partitions the cohort, `apply_mask` filters by Sample ID; every validation case survives `primary_mask` (A6); the cross-cohort genus basis is fixed before the CLR, with prevalence applied to the training cohort only (A8/A9); the opt-in severity scale cannot touch the primary encoding (A10) |
| **B** leakage | default confounders carry no tumour column; `include_tumor_location=True` raises on the full cohort / Healthy-only / PostSurgery-only / CRC+1-Healthy; succeeds CRC-only with exact site counts; `Tumor.Location.Site` is NaN for every non-cancer sample |
| **C** statistics | `MeanDiff`/`CliffsD` sign conventions; `clr_lm_da` recovers a planted effect with the right sign, is calibrated on null data, refuses a too-small arm, drops constant covariates; progression FDR corrects each marginal test once; metabolite normalisation is blind to non-detects outside its reference set (C6); `partial_spearman_grid` reproduces pingouin exactly (C7); transfer features harmonise detection depth and share one CLR delta (C8); replication keeps "not measurable" apart from "not replicated" and flags contradictions (C9) |
| **D** biology | `POLYAMINE_EC` lists producing reactions only; the pathway set excludes the universal precursors; proxies are pre-specified and non-overlapping; Kim/Sinha lookups find the expected direct+proxy sets; AGORA2 evidence comes from the prebuilt index, which matches the reconstructions on disk, and no notebook builds it (D5); the EC maps cover every compound and guild (D6); AGORA2 lookups are tri-state, match names safely and index producing reactions only (D7) |
| **E** hygiene | no notebook uses `SMOTE`, `TumorLoc_`, `Precursor`, or `'Adenoma'`/`'MP'` as a code-level group label; no notebook asserts the old HS-exclusion invariant; this file documents the policy; no active generator (E4); no blanket warning suppression (E5); no notebook-local genus/CLR helper (E6); the cohort counts quoted here match the data (E7); every output named here is declared in `output_contract.py` or listed as not produced (E8); every `utils` function an A–D check guards is reached by an executed notebook (E9) |

**Post-run output contract (`output_contract.py`).** `checks.py` runs before anything
executes; the output contract runs after each notebook. Every output a notebook declares
must exist, be written by that execution, and — for a CSV — carry a header row, the
required columns, enough rows and any required values (e.g. `differential_abundance_v2.csv`
must hold all three grouped comparisons for both assays); a pickle must hold its required
keys. Numbers this document quotes from results (NB05's shared-genus counts and transfer
statistics) are re-read from the run's tables and must match at the quoted precision. A
violation turns the notebook's OK into FAIL, and the same check gates reuse of an earlier
result. An output may be declared empty-able or optional only with a stated reason. Translate
Methods text only from outputs this check has confirmed.

---

## 11. Run order

```bash
python checks.py                       # must pass
python run_pipeline.py                 # 01, 01b, 02, 03, 05, 06, 08, 09; reuses valid results
python run_pipeline.py --smoke         # fast shake-out pass -- NOT publication output
python run_pipeline.py --dry-run       # shows every reuse decision and its reason
# NB10 (MICOM) runs separately, in the editor, after pip install -r requirements-micom.txt (section 8).
```

Fatal if they fail: 01, 02, 03, 06, 08, 09. Non-fatal: 01b, 05. A notebook that exits
cleanly but breaks its output contract (§10) has failed. Executed notebooks, HTML,
logs and `provenance.json` land in `Results/runs/<run_id>/`; tracked notebooks are never
modified. Outputs replaced by a run are kept in `Results/_archive/<run_id>/` (newest three).
Status and peak memory per notebook: `Results/logs/summary_v2.txt`.
NB03 live progress: `Results/logs/nb03_progress_v2.txt`.

## 12. Running on an HPC allocation (`dardel/`)

`run_pipeline.py` takes its core budget from two environment variables, separate
because they differ in what they are allowed to change:

| | default | effect of raising it |
|---|---|---|
| `KI_N_CORES` | 8 | wall time, and the adaptive permutation budget. `PROFILE_KEYS` excludes `KI_N_JOBS` because the estimators pin `n_jobs=1` and `random_state`, so a fit is worker-count independent; the permutation loop's early stopping is **not**, because it tests the exceedance count at joblib batch boundaries, and a different worker count moves those boundaries. Measured on Dardel: `N_perm` for the same target differed by up to 557 draws. |
| `KI_BLAS_THREADS` | 8 | **changes results.** BLAS reduction order depends on thread count, so numbers downstream of NB01 can move in their last digits. Reuse keys do **not** track it: change it only with `--fresh`, and re-verify the manuscript assertions against the new run. The runner prints a warning when it is off baseline. |

Both defaults reproduce the frozen baseline **on the machine that produced it**, and
`provenance.json` records both alongside `blas_threads_baseline`.

A run on different hardware is a new run, not a reproduction, and the gap is larger
than last-digit noise. Measured, laptop (Ryzen 7 6800H, Zen 3+) against Dardel
(EPYC 7742, Zen 2), same commit, same `inputs afb1eebccde3`, same pinned versions
down to the patch, same bundled OpenBLAS 0.3.29:

- `AUC_nested` moved on **all 36** NB03 targets, by up to **0.041**.
- One target crossed the `q<0.05` gate: N1,N8-diacetylspermidine, q 0.105 → 0.046,
  which added two SHAP figures the baseline does not have (252 figures, not 250).
- The 28 strong targets stayed at q ≈ 0.0016 on both; only the borderline ones moved.
- `R2_confounders` differed at 2e-16 — a plain ridge fit, no joblib workers involved.

That last line is the mechanism: OpenBLAS dispatches microarchitecture-specific GEMM
kernels, so the same library version reduces in a different order on Zen 2 and Zen 3+.
Nested CV then amplifies last-digit differences into percent-level ones, because
choosing hyperparameters is an argmax over near-tied fold scores and a tie that flips
selects a different model. Nothing here is a defect to fix; it is what a tree-ensemble
pipeline with model selection does across architectures. The consequence is procedural:
**the frozen baseline stays the laptop's**, and a Dardel run is evaluated against it
with `dardel/compare_to_baseline.py`, not substituted for it.

`dardel/` holds the port: `02_stage_inputs.sh` (laptop → Dardel, code as a git
bundle plus the 164 MB of inputs the pipeline actually hashes — never `Results/`),
`01_setup_env.sh` (the pinned environment, in project storage rather than the
25 GB / 100 K-file home), `run_pipeline.sbatch` (`-p shared`, workers from
`SLURM_CPUS_PER_TASK`, `KI_BLAS_THREADS` left at baseline), and `pull_results.sh`
(one-way, additive, per-run, refusing any destination inside `Results/`). The two
reasons the pull is one-way: `archive_results` moves the output directories and
`prune_archives` deletes all but the newest three, and the frozen run at `f14c7f9`
is what the manuscript's assertions are pinned to. `dardel/README.md` has the rest.
