# MaveDB GMM fixtures

## Bounded catalogue smoke input

`smoke/scores.tsv` and `smoke/metadata.tsv` are a bounded subset of the
canonical processed MaveDB tables. The source dataset is
`urn:mavedb:00000001-a-1` (`UBE2I imputed & refined`). Its retained metadata
identifies a single human protein-coding MAVE target: `target_name=UBE2I`,
`taxid=9606`, `analysis_types=["maves"]`, and `meta_study=FALSE`. The source
metadata reports 3,180 variants; all 3,180 have finite scores and protein HGVS.

The 500 score rows were selected once with Python's `random.Random(123)`
reservoir sampling over those eligible source rows, then sorted by
`source_row`. The original `dataset_id` and `source_row` values are preserved.
The subset has median score `0.4383076776291755` and scaled median absolute
deviation `0.5516950835168776` (scale factor 1.4826). The score table keeps the
canonical 16-column schema; metadata keeps the canonical 70-column schema and
one full source metadata record. This makes the fixture self-contained for
smoke runs without scanning the full canonical files.

The repository's [MaveDB README](../../../README.md) identifies the downloaded
MaveDB data as CC0. The fixture retains the source score-set accession and its
original metadata, including the publication attribution.

## Fixed-input comparisons

`reference/` contains fixed input values and expected outputs for deterministic
tests. The checks use the stored tables directly.

To regenerate the tables, run `reference/generate_reference.R` with Rscript
from the repository root. The script reads the original R implementation
from the sibling `ot_perturbation_catalog_mave_experiments` checkout. Set
`MAVEDB_GMM_REFERENCE_ROOT` to use a different location.

| File | Contents |
| --- | --- |
| `transform_inputs.tsv` | Eight scores with repeated HGVS and score values and missing nucleotide HGVS |
| `draws.tsv` | Fixed draws for five candidates, with 24 iterations per chain and two chains |
| `log_lik.tsv` | Fixed log likelihoods for eight observations per candidate and draw |
| `posterior_summary.tsv` | Mean, median, standard deviation, MAD, 5th and 95th percentiles, R-hat, bulk ESS and tail ESS |
| `relative_eff.tsv` | Relative efficiency per observation |
| `loo_pointwise.tsv` | Pointwise LPD, ELPD, effective parameter count, LOOIC, Pareto-k and MCSE |
| `loo_summary.tsv` | Aggregate LOO estimates and standard errors |
| `loo_compare.tsv` | Unfiltered comparison of `ko`, `del` and `neut` |
| `transformed_scores.tsv` | Score transforms and labels for fixed parameter summaries |
| `transformed_density.tsv` | Model densities on a five-point grid |

## Batch table fixtures

`tables/flexible/` and `tables/modes/` each hold six expected batch tables
using the fixed draws, likelihoods and eight scores above. The tables check
column order, candidate order and post-fit results.

`reader_all_failed_modes/` has a header-only score table and one sentinel
row in each companion table, keyed by the literal identifier `NA`.
`reader_filtered_best_modes/` checks a modes comparison where filtering
removes the highest-ELPD candidate. The winning retained candidate keeps
its negative ELPD difference from the unfiltered comparison.
