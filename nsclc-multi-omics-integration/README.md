# NSCLC multi-omics integration after HiNT CNV filtering

Run the entry points in numerical order. Paths are resolved from the code location,
so the launch working directory does not change the inputs or outputs:

1. `0.prepare_hint_cn_neutral_loops.py` filters the original NSCLC control and
   cancer merged-loop files with the shared 100-kb HiNT cancer-level mask and
   creates targeted/associated cancer-loop gene annotations.
2. `1.signal_at_loop_anchor_boxplots.py` repeats the ATAC and H3K27ac
   anchor-level signal analyses with the filtered control and cancer loops.
3. `2.hic_gene_peak_circos.py` rebuilds ATAC and H3K27ac gene--peak chord plots
   after removing candidates whose gene or peak endpoint overlaps the mask.
4. `3.loop_anchor_signal_expression_correlation.py --recompute` rebuilds the
   ATAC/RNA and H3K27ac/RNA pair tables from the targeted HiNT-neutral cancer
   loops, then redraws the correlation figures.
5. `4.plot_interval_veen.sh` performs the loop-pair-aware four-omics overlap
   analysis using the associated HiNT-neutral cancer-loop annotation.

All generated files are written below
`results/nsclc-multi-omics-integration/`. The scripts do not alter the original
loop calls or source multi-omics data.

## Shared paths

All filesystem roots are defined in `workflow_config.py`. `REPOSITORY_ROOT` is
`code/`, the parent containing both `nsclc-multi-omics-integration/` and
`patient-3d-genome-landscape/`.

| Content | Location relative to `code/` |
|---|---|
| Multi-omics inputs | `data/pan_cancer_hic_analysis/patient_multi_omics/` |
| NSCLC cancer cool files | `data/pan_cancer_hic_analysis/3_type_patient/NSCLC/single_sample/cool/cancer/` |
| Gene annotation and chromosome sizes | `reference/` |
| Multi-omics outputs | `results/nsclc-multi-omics-integration/` |
| Upstream patient path configuration | `patient-3d-genome-landscape/4.loop/workflow_paths.py` |

The CNV mask comes directly from the patient configuration's `RESULT_ROOT`,
followed by `03_CN_neutral_loops/NSCLC/res_100kb/cancer_level_HiNT_CNV_mask.bed`.
With the patient defaults, this is beneath
`patient-3d-genome-landscape/results/patient-3d-genome-landscape/4.loop/HiNT_CNV/`.
No duplicate mask path is maintained in the Circos scripts. The patient workflow's
relative `LOOP_RESULT_DIR` override is also respected.

The Shell Venn entry point obtains its six input/output paths through
`workflow_config.py --venn-paths`. It uses `python` by default; set `PYTHON` to
select the interpreter. Print the common path configuration with:

```bash
python nsclc-multi-omics-integration/workflow_config.py
```

The raw data and upstream mask must be prepared at these locations before a full
run; changing paths does not copy data or regenerate the CNV mask. The original
Cancer BEDPE filename contains a space (`NSCLC _cancer_merged_loops.bedpe`), which
is preserved in the configuration.

Use the top-level `2.hic_gene_peak_circos.py` to run CNV-filtered Circos analyses.
The nested calculation scripts supply the original calculation functions;
running them directly still bypasses the CNV-filtering wrapper. Correlation
analyses need `--recompute` to rebuild tables from the filtered loop annotation.
