# Microbial sources of CRC-associated faecal metabolites (v2.1)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24323834.svg)](https://doi.org/10.5281/zenodo.24323834)

This repository asks which gut bacteria produce the faecal metabolites that distinguish
colorectal cancer (CRC) from health. It uses public paired metagenome and metabolome data
and an evidence standard written down in `v2/CONTRACTS.md`. Most of that standard was fixed
before the results it governs, but not all of it: the primary form of the base-rate gate and
several other rules were set after the relevant results had been seen. Each rule is dated
against the results it governs in the manuscript's Additional file 1, and the commit history
here is the record behind it.

Version 2.0 replaced the thesis pipeline (tag `v1.0-thesis`); the two reach different
conclusions. Version 2.1 adds the post hoc analyses, the non-voting benchmark and an
exploratory follow-up, and changes which tier count is reported as primary.
[CHANGELOG.md](CHANGELOG.md) explains every change, and the [wiki](../../wiki) page
"What changed in v2.0" explains why the v1 results should not be used.

## What the analysis found

In 277 paired samples from Yachida et al. (2019), 20 metabolites separated healthy people
from early CRC and 18 from advanced CRC, against 0 and 3 species. Nothing separated early
from advanced CRC, or adenoma from health.

We tested 4,293 species–metabolite pairs on 47 target metabolites against five independent
classes of evidence (association, reference genome, gene reads in the patients' own
metagenomes, community metabolic models, and replication in a second cohort). A class counts
once however many tools it contains, and a source that calls more than a fifth of a target's
assessable pairs cannot support that target.

Applying that gate to every source, as the standard states it, **13 pairs reach the Supported
tier and none reaches the top tier**. Shuffling each class within its metabolite produces 5.01
such pairs by chance (95% interval 2 to 9), so about two fifths of the tier is expected without
any real agreement. Six of the 13 rest on association and replication alone, which cannot
distinguish production from uptake.

The pipeline as it was implemented gated only three of the five sources per target, which gives
82 Supported pairs against 45 expected, and one pair at the top tier (*Veillonella atypica* with
putrescine). Under the gate as stated that pair keeps gene evidence only. Both counts are
reported, and the choice to make the stated gate primary was made after the results were known.

For the 30 CRC-associated metabolites, 4 links survive against 1.59 expected, too few for the
null to resolve. Against eight literature-defined producer pairs the standard recovers three,
all of which had been examined before the set was fixed, and none of the five added without
consulting their tier.

The short version: with current public data, the faecal metabolites that mark CRC cannot be
traced to a microbial producer above chance. The [wiki](../../wiki) explains why, target by
target.

## Repository layout

```
v2/                  the pipeline
  CONTRACTS.md       every rule, dated; amendments were committed before the results they govern
  checks.py          56 pre-flight assertions; the pipeline will not run if one fails
  run_pipeline.py    notebooks NB01 to NB09 in order, with an output contract
  01_ ... 10_*.ipynb analysis notebooks
  targets/           the 47 targets and their export, origin and confounder gates
  genes/             class G: HUMAnN gene families attributed to species
  micom/             class M: community models, certified solver, forced secretion
  replication/       class X: Erawijantari 2020 replication; Nofinska 2026 overlap map
  calibration/       the tier-rule null and replication power analysis
  assemble_classes.py  tiers every pair by evidence class
  dardel/            batch scripts for the PDC Dardel cluster
```

## Running it

Python 3.12. Install `v2/requirements.lock`; the community models need
`v2/requirements-micom.txt` in addition. Data are the public tables of the curated
microbiome–metabolome collection (Muller et al. 2022) and curatedMetagenomicData, placed
under `Data/` as described in `v2/CONTRACTS.md`.

```
cd v2
python checks.py                 # must pass before anything runs
python run_pipeline.py           # NB01 to NB09
python targets/build_registry.py --results <run>
python replication/erawijantari_species.py --results <run>
python assemble_classes.py --results <run>
python calibration/class_null.py --results <run>
python calibration/replication_power.py --results <run>
```

The community-model batch (`v2/micom/`) used about 410 core-hours on a cluster.

## Status

The manuscript is in preparation. Until it is published, treat the results here as
preliminary. Earlier summaries of this work, including the 2026 MSc thesis, reported
"Trinity" producer pairs that do not hold up; see the changelog.

## Citing

Please cite the release you used and the original data publications: Yachida et al. 2019,
Erawijantari et al. 2020, Sinha et al. 2016 and Kim et al. 2020.

- v2.1: Nair A. Correlating-the-MGx-MBx-Axis, version 2.1. Zenodo; 2026.
  [DOI assigned when this release is archived]
- v2.0: Nair A. Correlating-the-MGx-MBx-Axis, version 2.0. Zenodo; 2026.
  https://doi.org/10.5281/zenodo.24323835
- All versions (resolves to the latest release): https://doi.org/10.5281/zenodo.24323834
