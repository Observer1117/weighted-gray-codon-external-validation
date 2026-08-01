# Article II: external biological validation

**Version:** `v1.0.0` (1 August 2026)  
**Status:** preprint; not peer reviewed

This repository is the complete reproducibility bundle for:

> Stassis Stashkevichyus. *External validation of a weighted Gray-code codon
> metric across saturation-genome-editing assays: a negative grouped
> benchmark*. Preprint v1.0.0, 1 August 2026.

## Result

The frozen panel contains 23,628 reconstructed missense SNVs from seven
published saturation-genome-editing score sets spanning six genes. Under the
primary leave-one-gene-out analysis, adding the fixed codon metric to a
transparent protein-sequence ridge model changed macro Spearman correlation by
only `5.056e-7`; the predeclared incremental-prediction claim failed four of
five success gates. This is a deliberately reported negative validation.

## Reproduce

The bundle includes the exact public response bytes, transcript CDS sequences,
substitution matrices, processed cohorts, out-of-fold predictions, result
tables, figures, manuscript source, and release manifest. Starting from the
frozen inputs:

```bash
python scripts/prepare_variants.py
python scripts/run_models.py
python scripts/run_site_blocked.py
python scripts/run_uncertainty.py
python scripts/make_figures.py
python scripts/make_latex_results.py
python -m unittest discover -s tests -v
latexmk -pdf -interaction=nonstopmode -halt-on-error -cd manuscript/article.tex
python scripts/build_release.py
```

The model-fitting scripts are deterministic with random seed `20260727`.
`PROTOCOL.md` is the prospective local development protocol. It was frozen
before fitting but was not deposited in a public time-stamped registry and is
not a formal preregistration. Its internal version remains `0.1.0` by design;
changing it during release preparation would falsify the protocol chronology.

## Main files

- `PROTOCOL.md`: frozen question, cohort, models, splits, metrics, and gates.
- `data/dataset_registry.json`: exact assay and transcript identifiers.
- `data/frozen_input_manifest.json`: input provenance and SHA-256 digests.
- `data/processed/primary_missense_snvs.csv`: reconstructed primary cohort.
- `results/out_of_fold_predictions.csv.gz`: gene- and assay-held-out
  predictions for every model.
- `results/failure_gate.json`: machine-readable predeclared decision.
- `manuscript/article.tex` and `manuscript/article.pdf`: article source and PDF.
- `manifest.json`: SHA-256 release inventory.

## Data reuse

Source score-set licenses and attribution are recorded in
`data/ATTRIBUTION.md`. Raw MaveDB records retain their score-set licenses;
processed data explicitly record that transformations were made. The
manuscript and author-created figures/tables are CC BY 4.0, original code is
MIT, and the complete scope map is in `LICENSE`.

This release intentionally contains no DOI or public repository URL. Those
identifiers will be added only after the bytes are deposited publicly. The
companion mathematical article is released as a separate preprint; the two
papers should be cited and interpreted together.
