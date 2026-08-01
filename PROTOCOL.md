# Frozen analysis protocol: external biological validation

Version: 0.1.0  
Frozen locally: 2026-07-27, before model fitting or outcome association tests.

This is a prospective development protocol included for auditability. It was
not deposited in a public time-stamped registry and must not be described as a
formal preregistration.

## Scientific question

Does the fixed weighted Gray-code codon metric from Article I contain
out-of-gene predictive information for experimentally measured effects of
human missense single-nucleotide variants after accounting for amino-acid
substitution and local protein-sequence features?

The admissible answer is yes, no, or inconclusive. Negative results will not
trigger a redefinition of the endpoint, feature, split, or success threshold.

## Frozen data

The seven score sets and their exact transcript accessions are listed in
`data/dataset_registry.json`. They comprise six genes and two independently
published BRCA2 assays. Eligibility was determined from metadata and score-file
schemas, not from associations between predictors and outcomes.

No eligible assay will be replaced after analysis begins. An assay may be
excluded only if one of these mechanical conditions fails:

1. fewer than 200 finite-score missense SNVs remain after the frozen filters;
2. more than 1% of syntactically eligible SNVs disagree with the transcript
   reference allele;
3. the CDS length is not divisible by three or does not terminate in a stop;
4. fewer than 20 synonymous or 20 nonsense SNV controls have finite scores;
5. synonymous and nonsense control medians are indistinguishable to within
   0.25 pooled control MAD.

Every exclusion and count must be written to the QC table. Adding or replacing
an assay requires a new protocol version.

## Variant reconstruction and primary cohort

Only HGVS coding substitutions of the form `c.NX>Y` (optionally preceded by a
transcript accession) are syntactically eligible. The reference base must match
the frozen CDS at one-indexed coding position `N`.

The standard nuclear genetic code is used. The primary cohort contains variants
that:

- change exactly one coding nucleotide;
- translate to a non-stop amino acid different from the reference amino acid;
- do not alter the initiating methionine at protein position 1;
- have a finite assay score.

Intronic offsets, UTR variants, multi-nucleotide variants, indels, synonymous
variants, nonsense variants, ambiguous bases, and reference mismatches are
excluded from the primary cohort. Synonymous and nonsense SNVs are retained
only as assay-orientation controls.

For each assay with raw score `s`, synonymous median `m_syn`, and nonsense
median `m_stop`, define

    y = (m_syn - s) / (m_syn - m_stop).

Thus the synonymous control median is zero and the nonsense control median is
one regardless of the original score direction. No winsorization is used in
the primary analysis.

## Frozen codon predictor

DNA bases are converted by `T -> U`. For the single changed codon,

    C = w_j [d_phase(ref, alt) + d_class(ref, alt)],

where `w = (4, 2, 1)`, `d_phase` is the exact squared fourth-root chord term
`2 * Gray-Hamming`, and `d_class` is the purine/pyrimidine class indicator.
The predictor is not refit.

## Baselines and fitted models

Unfitted scalar baselines:

1. codon position weight only;
2. transition/transversion indicator;
3. Grantham distance;
4. negative BLOSUM62 score;
5. negative PAM250 score.

Fitted models:

1. `nucleotide_ridge`: codon position, directed nucleotide change, and their
   interaction;
2. `protein_ridge`: Grantham, BLOSUM62, PAM250, reference and alternative
   amino-acid identities, directed amino-acid pair, normalized protein
   position, terminal distance, and an 11-residue position-specific local
   sequence window;
3. `protein_plus_codon`: all `protein_ridge` features plus the fixed codon
   metric;
4. `protein_plus_saturated_nt`: all `protein_ridge` features plus the complete
   position-by-directed-nucleotide interaction.

Ridge penalty is selected only inside the training partition from
`{0.01, 0.1, 1, 10, 100, 1000}` by grouped inner cross-validation minimizing
macro group RMSE. Continuous features use fixed, outcome-independent scales:
Grantham `/100`, BLOSUM `/5`, PAM `/10`, and codon metric `/20`; normalized
positions already lie in `[0,1]`. Indicator features remain in `{0,1}`.
Feature definitions and penalty grid are fixed.

## Splits

Primary: leave-one-gene-out. Both BRCA2 assays are held out together.

Secondary: leave-one-assay-out.

Diagnostic: five contiguous protein-position blocks per assay. These folds are
not used to establish the external claim.

No variant, site, assay, or gene from a held-out group is used to fit model
coefficients or select hyperparameters for that group.

## Metrics

Primary metric: macro-average Spearman correlation across held-out genes.

Secondary continuous metrics: per-gene and per-assay Spearman correlation,
Pearson correlation, RMSE, MAE, out-of-sample R-squared, and calibration
intercept/slope from `observed = intercept + slope * predicted`.

Secondary high-confidence classification:

- functionally normal: `y <= 0.3`;
- functionally abnormal: `y >= 0.7`;
- `0.3 < y < 0.7`: gray zone, excluded only from this secondary task.

Continuous held-out predictions are evaluated by AUROC, average precision, and
Brier score after a logistic calibration fitted within the corresponding
training fold.

## Uncertainty and dependence

Variants at the same amino-acid site are dependent. Per-assay uncertainty uses
site-cluster bootstrap resampling. Primary model differences use:

- the six gene-level paired differences;
- a gene-cluster bootstrap with 10,000 fixed-seed replicates;
- an exact two-sided sign-flip test across genes.

The bootstrap interval is a finite-panel sensitivity interval, not a
population-sampling confidence interval for all possible genes.

Random seed: 20260727.

## Predeclared success and failure criteria

The codon metric supports an external incremental-prediction claim only if all
of the following hold for `protein_plus_codon` versus `protein_ridge` under
leave-one-gene-out evaluation:

1. macro Spearman improvement is at least 0.02;
2. the 95% gene-cluster bootstrap interval for the improvement has lower bound
   above zero;
3. improvement is positive in at least five of six genes;
4. RMSE does not worsen by more than 2%;
5. the direction of the macro Spearman improvement is also positive in the
   leave-one-assay-out analysis.

Failure of any item rejects the incremental-prediction claim for this frozen
panel. A codon-only macro Spearman below 0.10 is separately designated
practically weak. No threshold will be relaxed after results are known.

## Declared limitations

This panel is restricted to human SGE assays and does not represent all genes,
phenotypes, tissues, organisms, mutation processes, or clinical ascertainment.
The local protein model is a transparent sequence baseline, not a
state-of-the-art evolutionary or structure-aware predictor. The study tests
incremental information in a fixed coarse codon metric; it does not test every
possible codon representation.
