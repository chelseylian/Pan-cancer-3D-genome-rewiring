# HiNT CNV-corrected loop analysis

## Patient HiNT relative-CN inference

Full-depth Hi-C allValidPairs are streamed into non-overlapping 50-kb and
100-kb autosomal bins. Each inter-bin contact contributes one count to both
contact ends, while a diagonal contact contributes once. These row sums are
equivalent to one-dimensional coverage obtained from a raw, unbalanced,
symmetric contact matrix.

For each sample, GC content, mappability, and restriction-site density are
modelled with the HiNT Poisson generalized additive model. HiNT working
residuals are segmented with BIC-seq2 0.7.2 using lambda 3 and bootstrap mode.
The resulting segment values are relative copy-ratio signals and are not
interpreted as absolute integer copy number.

The primary analysis uses 100-kb segments and the HiNT threshold
`segment_mean > +0.3` for relative gain or `< -0.3` for relative loss. A
same-direction event must occur in at least two tumor samples. A same-direction
event found in a strict majority of normal samples is treated as a recurrent
normal/reference artifact and removed from the cancer-level mask. The scripts
also retain 50-kb and call-definition sensitivity outputs.

## CN-neutral loop definition

Original differential-loop calls are not recalled. A loop is classified as
CNV-associated when either anchor overlaps the cancer-level HiNT mask; both
anchors must be neutral for the loop to enter the sensitivity analysis. The
updated loop length, intensity, loop-associated DEG, UpSet, GO, structural
heterogeneity, and convergence analyses all read the same CN-neutral files.

GO biological-process enrichment uses `clusterProfiler::enrichGO` with nominal
P values, followed by semantic redundancy reduction with `simplify`. Figure J
uses the six prespecified pan-oncogenic programs (cell cycle, DNA replication,
chromosome segregation, DNA repair, apoptosis, and immune response) and the
original DEG-matched and chromosome-wise loop-shift null models.

## Cell-line HiNT implementation

Raw, unbalanced observed contacts are extracted from the 45 hg19 `.hic` files
at 100-kb resolution. The same HiNT Poisson-GAM/BIC-seq2 implementation and
absolute segment cutoff of 0.3 are applied to each cell line. Existing
`merged_loops.bedpe` calls are filtered by each sample's mask; loop calling is
not repeated. Jaccard, pathway, loop-length, and loop-intensity analyses then
use only those filtered loop sets.

## NSCLC multi-omics integration

The original NSCLC control and cancer merged-loop sets are filtered
independently with the shared 100-kb NSCLC cancer-level HiNT mask. These two
files are the common inputs for ATAC and H3K27ac anchor-signal analyses. Cancer
loops are annotated using TSS windows of 1 kb (targeted) and 100 kb
(associated), and the targeted table is used for peak-signal/expression
correlations. Circos candidates are filtered when either the gene or regulatory
peak endpoint overlaps the same HiNT mask before Hi-C contacts are extracted.
