# NSCLC multi-omics integration after HiNT CNV filtering

Run these scripts from the repository root in numerical order:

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
   analysis.

