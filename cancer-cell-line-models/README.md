# Pan-cancer cell-line 3D-genome models

The directory order mirrors the patient workflow:

1. `1.interaction_decay`
2. `2.compartment`
3. `3.TAD`
4. `4.loop`

Run scripts from the repository root. Cell-line results are written beneath
`output/`, using the same numbered analysis structure (for example,
`output/3.TAD/` and `output/4.loop/`). Source data remain beneath `data/` and
reference files beneath `reference/`.

The loop workflow does not recall loops after CNV inference. It infers 100-kb
relative CN profiles from raw, unbalanced `.hic` contacts using the HiNT
Poisson-GAM and BIC-seq2 workflow, classifies segments using the published HiNT
absolute log2 copy-ratio cutoff of 0.3, and removes an existing loop when either
anchor overlaps a relative-CNV bin. The downstream Jaccard,
pathway-relationship, pathway-enrichment, loop-length, and loop-intensity scripts
read the resulting CN-neutral loop set.

