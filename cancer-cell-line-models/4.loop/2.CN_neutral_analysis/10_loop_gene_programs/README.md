# Final cell-line loop figures

This directory contains source code for the two final cell-line figures. It
does not contain copied PDFs or generated result tables.

The loop annotation uses the original hg19 anchors from the 41 cell lines,
GENCODE v19 strand-aware zero-based TSS positions, and a `[TSS-2000,
TSS+2000)` window. A one-base overlap with either original anchor assigns a
gene. Genes are deduplicated by symbol within cancer; `protein_coding` and all
other known gene types are the two plotted classes.

The heatmap uses the same 1,823 reference genes as the patient workflow,
tumor-cohort expression, ddof=0 reference-gene z-scores, Spearman
correlations, and cancer-wise BH correction. MCL and T-ALL remain missing
because no matching expression cohort exists.

Set `CELL_LINE_LOOP_ROOT`, `CELL_GROUP`, `GENCODE_V19_BED`, and
`EXPRESSION_ROOT` before running. `PREVIOUS_CELL_LINE_ANALYSIS` is optional
and is only used for the historical 1 kb comparison audit.

Run from `2.CN_neutral_analysis`:

```bash
python 10_loop_annotation/analyze_direct_loop_biotypes.py
python 10_loop_annotation/analyze_cell_cycle_correlations.py
```

The first script must run before the second. Use `--plot-only` to redraw from
intermediate tables produced in an external result directory.

The annotation operation is consistent with the final patient method in TSS
window, overlap, deduplication, and biotype classification. The populations
differ: cell lines use nine hg19 cancer groups and called CN-neutral loops;
patients use NSCLC, BRCA, and LAML differential loops, with LAML annotated on
hg38.
