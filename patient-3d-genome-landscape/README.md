# Patient 3D-genome landscape

Scripts are ordered according to the manuscript analysis:

1. `1.interaction_decay`
2. `2.compartment`
3. `3.TAD`
4. `4.loop`

Within `4.loop`, loop calling and differential testing are upstream operations.
`1.CNV_correction` derives relative CN profiles from full-depth allValidPairs
with the HiNT Poisson-GAM and BIC-seq2 workflow. The primary robustness analysis
uses 100-kb segments and the published HiNT copy-ratio cutoff of ±0.3. A
cancer-level mask retains same-direction events observed in at least two tumor
samples after recurrent normal artifacts are removed. Loops with either anchor
in this mask are excluded.
`2.CN_neutral_analysis` contains the downstream length, intensity, DEG, GO, and
functional-convergence analyses. These scripts must receive CN-neutral loop
tables, not the unfiltered differential-loop tables.

Build the allValidPairs coverage utility before running patient CNV inference:

```bash
make -C patient-3d-genome-landscape/4.loop/1.CNV_correction/bin
```

Input data are read from `data/`, while generated patient HiNT results are
written below `results/patient-3d-genome-landscape/4.loop/HiNT_CNV/`.
