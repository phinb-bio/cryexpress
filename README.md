# CryExpress

Supplementary data and sensitivity analysis for:

> Calibrating regulatory sequence models for locus-level prediction of *cry* gene
> expression in *Bacillus thuringiensis*.
> Nguyen Bang Phi, Institute of Green and Sustainable Technology, Thu Dau Mot University.
> Submitted to *TNU Journal of Science and Technology*.

## What this repository contains

| Path | Contents |
|---|---|
| `data/S1_genomes.csv` | The 20 *Bacillus cereus sensu lato* genomes, with assembly accessions |
| `data/S2_locus_scores.csv` | All 132 pesticidal protein loci: six component scores, weighted score, class, mass-spectrometry label, and the components used in each score |
| `data/S3_promoter_set.csv` | Provenance of the two promoter consensus sequences |
| `data/S4_reference_proteins.csv` | All 1070 reference pesticidal proteins. Name and length are read from the source FASTA; protein class and the crystal-forming flag are derived by the rule in S6, which reproduces the pipeline's own 269 annotated rows exactly. The last column marks the 269 with at least one blastp hit |
| `data/S5_software_params.csv` | Software versions, thresholds, window sizes and the random seed |
| `data/S6_components_thresholds.csv` | The six score components, the scoring function and the classification thresholds |
| `data/S7_cpcr_boxes.csv` | CpcR box occurrence by protein family |
| `data/S8_weight_sensitivity.csv` | Sensitivity of the pooled AUC to the component weights, as reported in Table S8 |
| `analysis/weight_sensitivity.py` | Weight sensitivity analysis (see below) |
| `analysis/sensitivity_weightings.csv` | AUC under alternative weightings |
| `analysis/sensitivity_dirichlet.csv` | AUC distribution over 5000 random weightings |

Cells marked `NOT_RECORDED` are values the pipeline did not log. They are left as
they are rather than filled with a plausible estimate.

## The locus score

Each locus is scored on up to six weighted components: open reading frame integrity
(0.30), sporulation-dependent promoter (0.25), host regulator integrity (0.15),
ribosome-binding site with the STAB-SD element (0.10), transcription terminator (0.10)
and helper protein (0.10). Not every component applies at every locus: the helper
component applies only to the P20-dependent families, and a component without evidence
is dropped rather than scored as zero. The score is the weighted mean over the
components actually used,

    score = min(100 * sum_i(w_i * s_i) / sum_i(w_i), c)

where `c` is a ceiling set by open reading frame status that caps a severely truncated
or split locus at 30. Loci are called expressed-likely at 70 or above, uncertain between
40 and 70, and silent-likely below 40. Both cut-offs were fixed before any locus was
scored.

## Weight sensitivity

The six weights were chosen a priori, not fitted. `analysis/weight_sensitivity.py`
asks whether the reported AUC depends on that choice:

    python weight_sensitivity.py data/S2_locus_scores.csv analysis/sensitivity

It recomputes the score under the shipped weights, under equal weights, with each
component removed in turn, with each component alone, and under 5000 weight vectors
drawn uniformly from the simplex (seed 20261114).

## Reproducing the pipeline

The scoring pipeline itself is not yet in this repository. The data files here are its
output, and `data/S5_software_params.csv` lists the software versions and parameters
needed to rerun it.

## Licence

The data files under `data/` are licensed CC BY 4.0 (`data/LICENSE`). The code,
including everything under `analysis/`, is licensed MIT (`LICENSE`).
