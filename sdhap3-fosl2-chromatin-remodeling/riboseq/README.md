# Ribo-seq preprocessing

The five sample-specific source folders were consolidated into one sample-table
driven workflow. This removes duplicated code and prevents paths from drifting
between A549 and BEAS-2B replicates.

## Setup

Copy the example configuration and edit only local data/reference locations:

```bash
cp 00.config/config.example.sh 00.config/config.sh
```

The sample table is `00.config/samples.tsv`. It preserves the relative FASTQ
locations used by the source sample configurations; edit the table if the
public data package uses a uniform layout.

## Execution order

```bash
bash 01.scripts/01_trim_adapters.sh A549_1
bash 01.scripts/02_remove_rrna.sh A549_1
bash 01.scripts/03_downsample_reads.sh A549_1
bash 01.scripts/04_align_star.sh A549_1
```

Use `run_all_samples.sh` to process every row in the sample table. The workflow
retains the source analysis settings: three Flexbar rounds, Bowtie2 rRNA
depletion from the first-round trimmed reads (`TRIM1`), deterministic
downsampling to 32 million reads, STAR end-to-end alignment to hg38, up to 20
reported mappings, and genome plus transcriptome BAM output.

RiboCode/ORF-calling commands are not included because their exact command
provenance was not present in the source directory. The configured RiboCode
annotation uses the same hg38 GTF as STAR; see the repository provenance report.
