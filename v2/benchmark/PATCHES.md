# Packaging changes needed to run the benchmark (CONTRACTS 5d-vii)

None of these changes touches what either tool computes. They are recorded so the run can be
reproduced and described exactly in Methods.

## MIMOSA2 (borenstein-lab/MIMOSA2, commit 581b307)

`devtools` and `biomartr` were removed from `DESCRIPTION` (Imports) and `NAMESPACE`
(`import(...)`). Neither installs on Dardel: both depend on packages (`fs`, `ragg`) that need
system libraries (`libuv`, `freetype`) absent from the compute nodes.

Neither is used on the analysis path:
- `devtools` appears only in a commented-out `load_all()` and a roxygen tag;
- `biomartr` is imported only for `download_reference_data()` and
  `download_ribosomal_ref_seqs()`, which the manualAGORA route never calls.

The networks MIMOSA2 reads in manualAGORA mode are written from AGORA2 by
`mimosa2_networks.py` (5d-vii(3)).

## MelonnPan (biobakery/melonnpan, master)

MelonnPan lists `AssocTests` in Depends, but `AssocTests` has been removed from CRAN. It is used
only by `melonnpan.predict()` (Tracy–Widom statistic for the RTSI score), not by
`melonnpan.train()`, which is what the benchmark runs. The run script first tries the last
archived CRAN release (`AssocTests_1.0-1`). Only if that fails does it drop `AssocTests` from
MelonnPan's DESCRIPTION; the job log records which happened.

## MIMOSA2 network column (second run)

MIMOSA2's CMP calculation multiplies stoichiometry by `normalized_copy_number`. In its own AGORA
files that column converts 16S read counts to per-cell abundance (gene copies per 16S copy).
Shotgun species abundances need no such correction, so the generated networks carry 1, the
value MIMOSA2 itself assigns on its gene-profile route.

## MelonnPan parallel workers (second run)

`melonnpan.train()` runs its cross-validation on a `doParallel` cluster. The worker processes
did not inherit the private library path, so `R_LIBS_USER` is now exported in the job and set
in the R script. This does not affect what is computed.

## MIMOSA2 memory and reversibility (third run)

The third run was killed for exceeding 7.1 GB while MIMOSA2 expanded 2.6 million network edges
across 277 samples. MIMOSA2 scores each compound only from the edges in which it is a reactant or
product (`get_species_cmp_scores`), so the networks are now pruned to edges touching one of the 45
target compounds, in any compartment. Target scores are unchanged by this.

MIMOSA2's scoring keeps only edges with `Reversible == 0`, the convention it applies to its own
networks, so the generated files carry a `Reversible` column equal to `Rev`. A reversible reaction
would contribute nothing either way: its forward and reverse edges cancel.
