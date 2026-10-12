#!/bin/bash
set -euo pipefail

SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
PYTHON_BIN="${PYTHON:-python}"
# Resolve paths through the same configuration as the Python analyses.
path_output=$("$PYTHON_BIN" "$SCRIPT_DIR/workflow_config.py" --venn-paths)
mapfile -t workflow_paths <<< "$path_output"
ATAC_BED="${workflow_paths[0]}"
H3K27AC_BED="${workflow_paths[1]}"
LOOP_FILE="${workflow_paths[2]}"
RNA_FILE="${workflow_paths[3]}"
GTF_TABLE="${workflow_paths[4]}"
OUTDIR="${workflow_paths[5]}"

mkdir -p "$OUTDIR"

PROMOTER_UP=3000
PROMOTER_DOWN=3000

echo "Step 1: Prepare ATAC intervals..."
awk 'BEGIN{OFS="\t"} $1!~/^#/ && NF>=3 && $2~/^[0-9]+$/ && $3~/^[0-9]+$/ && $2>=0 && $3>$2 {print $1,$2,$3,"ATAC_"NR}' "$ATAC_BED" | sort -k1,1 -k2,2n > "$OUTDIR/ATAC.diff.bed"
echo "ATAC intervals: $(wc -l < $OUTDIR/ATAC.diff.bed)"

echo "Step 2: Prepare H3K27ac intervals..."
awk 'BEGIN{OFS="\t"} $1!~/^#/ && NF>=3 && $2~/^[0-9]+$/ && $3~/^[0-9]+$/ && $2>=0 && $3>$2 {print $1,$2,$3,"H3K27ac_"NR}' "$H3K27AC_BED" | sort -k1,1 -k2,2n > "$OUTDIR/H3K27ac.diff.bed"
echo "H3K27ac intervals: $(wc -l < $OUTDIR/H3K27ac.diff.bed)"

echo "Step 3: Prepare paired loop anchors..."
awk 'BEGIN{OFS="\t"} NR==1{next} NF>=6 && $2~/^[0-9]+$/ && $3~/^[0-9]+$/ && $5~/^[0-9]+$/ && $6~/^[0-9]+$/ {loop_id="loop"NR; if($2>=0 && $3>$2){print $1,$2,$3,loop_id,"anchor1"}; if($5>=0 && $6>$5){print $4,$5,$6,loop_id,"anchor2"}}' "$LOOP_FILE" | sort -k1,1 -k2,2n > "$OUTDIR/loop_anchors.paired.bed"
echo "Loop anchors: $(wc -l < $OUTDIR/loop_anchors.paired.bed)"

echo "Step 4: Prepare DEG list..."
"$PYTHON_BIN" - <<EOF
import pandas as pd
rna = pd.read_csv("$RNA_FILE")
rna.columns = ["Genes"] + list(rna.columns[1:])
rna = rna[(rna["FDR"] < 0.05) & (rna["log2FC(Tumor/Control)"].abs() > 0)]
rna["Genes"].dropna().astype(str).drop_duplicates().to_csv("$OUTDIR/DEG_genes.txt", index=False, header=False)
deg_count = rna["Genes"].dropna().astype(str).drop_duplicates().shape[0]
print("DEG count:", deg_count)
with open("$OUTDIR/deg_count.txt", "w") as f:
    f.write(str(deg_count))
EOF
echo "DEG count saved"

echo "Step 5: Build DEG promoter intervals..."
"$PYTHON_BIN" - <<EOF
import pandas as pd

gtf_file = "$GTF_TABLE"
deg_file = "$OUTDIR/DEG_genes.txt"
out_file = "$OUTDIR/DEG_promoters.bed"

promoter_up = int("$PROMOTER_UP")
promoter_down = int("$PROMOTER_DOWN")

deg = set(pd.read_csv(deg_file, header=None)[0].astype(str))
gtf = pd.read_csv(gtf_file, sep="\t", dtype=str)

gtf = gtf[gtf["type"] == "gene"].copy()
gtf = gtf[gtf["gene_name"].astype(str).isin(deg)].copy()

gtf["start"] = gtf["start"].astype(int)
gtf["end"] = gtf["end"].astype(int)

records = []

for _, row in gtf.iterrows():
    chrom = row["seqnames"]
    strand = row["strand"]
    gene = row["gene_name"]

    if strand == "+":
        tss = row["start"] - 1
        s = tss - promoter_up
        e = tss + promoter_down
    else:
        tss = row["end"]
        s = tss - promoter_down
        e = tss + promoter_up

    if s < 0:
        s = 0

    if e > s:
        records.append([chrom, s, e, gene, 0, strand])

prom = pd.DataFrame(records, columns=["chr", "start", "end", "gene", "score", "strand"])
prom = prom.drop_duplicates()
prom = prom.sort_values(["chr", "start", "end"])
prom.to_csv(out_file, sep="\t", index=False, header=False)

print("DEG promoter count:", prom.shape[0])
with open("$OUTDIR/promoter_count.txt", "w") as f:
    f.write(str(prom.shape[0]))
EOF

echo "Step 6: Intersect loop anchors with ATAC, H3K27ac and DEG promoters..."
bedtools intersect -a "$OUTDIR/loop_anchors.paired.bed" -b "$OUTDIR/ATAC.diff.bed" -wa -wb > "$OUTDIR/loop_anchor_overlap_ATAC.txt"
echo "ATAC overlaps: $(wc -l < $OUTDIR/loop_anchor_overlap_ATAC.txt)"

bedtools intersect -a "$OUTDIR/loop_anchors.paired.bed" -b "$OUTDIR/H3K27ac.diff.bed" -wa -wb > "$OUTDIR/loop_anchor_overlap_H3K27ac.txt"
echo "H3K27ac overlaps: $(wc -l < $OUTDIR/loop_anchor_overlap_H3K27ac.txt)"

bedtools intersect -a "$OUTDIR/loop_anchors.paired.bed" -b "$OUTDIR/DEG_promoters.bed" -wa -wb > "$OUTDIR/loop_anchor_overlap_DEG_promoter.txt"
echo "Promoter overlaps: $(wc -l < $OUTDIR/loop_anchor_overlap_DEG_promoter.txt)"

echo "Step 7: Generate loop-pair-aware 4-omics events..."
"$PYTHON_BIN" - <<EOF
import os
import pandas as pd

outdir = "$OUTDIR"

print("Debug: Reading loop anchors...")
anchors = pd.read_csv(os.path.join(outdir, "loop_anchors.paired.bed"), sep="\t", header=None, names=["chr","start","end","loop_id","anchor_side"])
print(f"Total anchors: {len(anchors)}")
print(f"Unique loops: {anchors['loop_id'].nunique()}")

def read_overlap(file, mode):
    if (not os.path.exists(file)) or os.path.getsize(file) == 0:
        print(f"Warning: {file} is empty or doesn't exist")
        return pd.DataFrame()
    df = pd.read_csv(file, sep="\t", header=None)
    if mode == "peak":
        out = df.iloc[:, [3,4,8]].copy()
        out.columns = ["loop_id","anchor_side","feature_id"]
    else:
        out = df.iloc[:, [3,4,8]].copy()
        out.columns = ["loop_id","anchor_side","gene"]
    print(f"Read {len(out)} overlaps from {file}")
    return out.drop_duplicates()

atac = read_overlap(os.path.join(outdir, "loop_anchor_overlap_ATAC.txt"), "peak")
h3 = read_overlap(os.path.join(outdir, "loop_anchor_overlap_H3K27ac.txt"), "peak")
prom = read_overlap(os.path.join(outdir, "loop_anchor_overlap_DEG_promoter.txt"), "promoter")

anchor_keys = anchors[["loop_id","anchor_side"]].drop_duplicates().copy()
anchor_keys["event_id"] = anchor_keys["loop_id"].astype(str) + "|" + anchor_keys["anchor_side"].astype(str)
print(f"Unique anchor keys: {len(anchor_keys)}")

atac_keys = set((atac["loop_id"].astype(str) + "|" + atac["anchor_side"].astype(str)).tolist()) if atac.shape[0] > 0 else set()
h3_keys = set((h3["loop_id"].astype(str) + "|" + h3["anchor_side"].astype(str)).tolist()) if h3.shape[0] > 0 else set()
print(f"ATAC keys: {len(atac_keys)}")
print(f"H3K27ac keys: {len(h3_keys)}")

promoter_gene_dict = {}
if prom.shape[0] > 0:
    for _, r in prom.iterrows():
        key = str(r["loop_id"]) + "|" + str(r["anchor_side"])
        promoter_gene_dict.setdefault(key, set()).add(str(r["gene"]))
print(f"Promoter keys: {len(promoter_gene_dict)}")

records = []
venn_records = []

for idx, r in anchor_keys.iterrows():
    if idx % 100 == 0:
        print(f"Processing anchor {idx}/{len(anchor_keys)}")
    
    loop_id = str(r["loop_id"])
    cre_side = str(r["anchor_side"])
    opposite_side = "anchor2" if cre_side == "anchor1" else "anchor1"

    cre_key = loop_id + "|" + cre_side
    opposite_key = loop_id + "|" + opposite_side

    has_atac = cre_key in atac_keys
    has_h3 = cre_key in h3_keys
    has_same_promoter = cre_key in promoter_gene_dict
    has_opposite_promoter = opposite_key in promoter_gene_dict
    has_any_promoter = has_same_promoter or has_opposite_promoter

    event_id = loop_id + "|" + cre_side + "_CRE"

    venn_records.append({
        "event_id": event_id,
        "loop_id": loop_id,
        "cre_anchor": cre_side,
        "opposite_anchor": opposite_side,
        "ATAC_on_CRE_anchor": has_atac,
        "H3K27ac_on_CRE_anchor": has_h3,
        "DEG_promoter_on_same_anchor": has_same_promoter,
        "DEG_promoter_on_opposite_anchor": has_opposite_promoter,
        "DEG_promoter_on_any_anchor": has_any_promoter
    })

    if has_atac and has_h3 and has_any_promoter:
        if has_same_promoter:
            for gene in sorted(promoter_gene_dict[cre_key]):
                records.append({
                    "event_id": event_id,
                    "loop_id": loop_id,
                    "CRE_anchor": cre_side,
                    "promoter_anchor": cre_side,
                    "promoter_relation": "same_anchor",
                    "target_gene": gene
                })

        if has_opposite_promoter:
            for gene in sorted(promoter_gene_dict[opposite_key]):
                records.append({
                    "event_id": event_id,
                    "loop_id": loop_id,
                    "CRE_anchor": cre_side,
                    "promoter_anchor": opposite_side,
                    "promoter_relation": "opposite_anchor",
                    "target_gene": gene
                })

venn_df = pd.DataFrame(venn_records)
final = pd.DataFrame(records)

print(f"Venn records created: {len(venn_df)}")
print(f"Final events: {len(final)}")

if venn_df.empty:
    print("WARNING: venn_df is empty, creating empty dataframe with correct columns")
    venn_df = pd.DataFrame(columns=[
        "event_id", "loop_id", "cre_anchor", "opposite_anchor",
        "ATAC_on_CRE_anchor", "H3K27ac_on_CRE_anchor",
        "DEG_promoter_on_same_anchor", "DEG_promoter_on_opposite_anchor",
        "DEG_promoter_on_any_anchor"
    ])

if final.empty:
    print("WARNING: final is empty, creating empty dataframe with correct columns")
    final = pd.DataFrame(columns=[
        "event_id", "loop_id", "CRE_anchor", "promoter_anchor",
        "promoter_relation", "target_gene"
    ])

venn_df.to_csv(os.path.join(outdir, "loop_pair_aware_event_evidence_matrix.txt"), sep="\t", index=False)
final.to_csv(os.path.join(outdir, "loop_pair_aware_4omics_events.txt"), sep="\t", index=False)

if final.shape[0] > 0:
    final[["target_gene"]].drop_duplicates().sort_values("target_gene").to_csv(
        os.path.join(outdir, "loop_pair_aware_4omics_target_DEG_genes.txt"),
        sep="\t", index=False, header=False
    )
else:
    open(os.path.join(outdir, "loop_pair_aware_4omics_target_DEG_genes.txt"), "w").close()

candidate_genes = ["SDHAP3", "CCNJL", "FBXO28", "GOLGA7B", "TNFSF4", "C1orf220"]
final_genes = set(final["target_gene"].astype(str)) if final.shape[0] > 0 else set()
pd.DataFrame({
    "gene": candidate_genes,
    "retained": [g in final_genes for g in candidate_genes]
}).to_csv(os.path.join(outdir, "candidate_gene_retention_status.txt"), sep="\t", index=False)

print("Loop-pair-aware final events:", final.shape[0])
print("Loop-pair-aware final target genes:", len(final_genes))
print(f"Evidence matrix saved to: {os.path.join(outdir, 'loop_pair_aware_event_evidence_matrix.txt')}")
EOF

echo "Step 8: Check generated files..."
ls -lh "$OUTDIR"/*.txt "$OUTDIR"/*.bed 2>/dev/null || echo "Some files may be missing"

echo "Step 9: Draw pair-aware Venn plot..."
Rscript - <<'EOF' "$OUTDIR"
args <- commandArgs(trailingOnly = TRUE)
outdir <- args[1]

library(data.table)
library(VennDiagram)
library(grid)

plot_outdir <- file.path(outdir, "plot")
dir.create(plot_outdir, showWarnings = FALSE, recursive = TRUE)

cat("Outdir:", outdir, "\n")
cat("Plot outdir:", plot_outdir, "\n")

mat_file <- file.path(outdir, "loop_pair_aware_event_evidence_matrix.txt")
cat("Checking file:", mat_file, "\n")
cat("File exists:", file.exists(mat_file), "\n")

if (file.exists(mat_file) && file.info(mat_file)$size > 0) {
  mat <- fread(mat_file, sep = "\t", header = TRUE, data.table = FALSE)
  cat("Matrix dimensions:", dim(mat), "\n")

  ATAC <- mat$event_id[mat$ATAC_on_CRE_anchor == TRUE]
  H3K27ac <- mat$event_id[mat$H3K27ac_on_CRE_anchor == TRUE]
  DEG <- mat$event_id[mat$DEG_promoter_on_any_anchor == TRUE]

  ATAC <- unique(ATAC[!is.na(ATAC)])
  H3K27ac <- unique(H3K27ac[!is.na(H3K27ac)])
  DEG <- unique(DEG[!is.na(DEG)])

  cat("ATAC events:", length(ATAC), "\n")
  cat("H3K27ac events:", length(H3K27ac), "\n")
  cat("DEG promoter events:", length(DEG), "\n")

  gene_list <- list(
    "ATAC on CRE anchor" = ATAC,
    "H3K27ac on CRE anchor" = H3K27ac,
    "DEG promoter on loop anchor" = DEG
  )

  # Output summary statistics
  count_df <- data.frame(
    set = names(gene_list),
    count = sapply(gene_list, length)
  )
  write.table(
    count_df,
    file.path(outdir, "loop_pair_aware_venn_counts.txt"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )

  common_3 <- Reduce(intersect, gene_list)
  write.table(
    common_3,
    file.path(outdir, "loop_pair_aware_common_event_ids.txt"),
    quote = FALSE, row.names = FALSE, col.names = FALSE
  )

  # Create the Venn object
  venn_obj <- venn.diagram(
    x = gene_list,
    filename = NULL,
    imagetype = "png",
    height = 2400,
    width = 2400,
    resolution = 300,
    compression = "lzw",
    lwd = 2,
    col = c("white", "white", "white"),   # White borders
    fill = c("#57a574", "#cf6969", "#f7c971"),  # Fill colors
    alpha = 0.5,
    cex = 1.4,
    fontface = "plain",
    fontfamily = "sans",
    cat.cex = 1.2,
    cat.fontface = "plain",
    cat.fontfamily = "sans",
    cat.col = c("black", "black", "black"),
    margin = 0.08
  )

  # Save PNG
  png(
    filename = file.path(plot_outdir, "loop_pair_aware_4omics_venn.png"),
    width = 2400, height = 2400, res = 300
  )
  grid.newpage()
  grid.draw(venn_obj)
  grid.text(
    "Loop-pair-aware Multi-Omics Regulatory Events",
    x = 0.5, y = 0.97,
    gp = gpar(fontsize = 18, fontface = "plain")
  )
  dev.off()

  # Save PDF
  pdf(
    file = file.path(plot_outdir, "loop_pair_aware_4omics_venn.pdf"),
    width = 8, height = 8
  )
  grid.newpage()
  grid.draw(venn_obj)
  grid.text(
    "Loop-pair-aware Multi-Omics Regulatory Events",
    x = 0.5, y = 0.97,
    gp = gpar(fontsize = 14, fontface = "plain")
  )
  dev.off()

  cat("Venn plot saved to:", plot_outdir, "\n")
  print(count_df)
  cat("Common events:", length(common_3), "\n")
} else {
  cat("Evidence matrix file not found or empty\n")
  cat("File path:", mat_file, "\n")
}
EOF
