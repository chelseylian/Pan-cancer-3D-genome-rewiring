#!/usr/bin/env python3
"""Figure J: seven-program pan-oncogenic convergence under two null models.

All inputs are read-only. Outputs are confined to this script's directory.
The final program union includes Metabolic process.
The loop null uses one independent circular shift per cancer/chromosome/iteration;
both anchors of every cis loop receive the same shift. This is the standard
chromosome-wise circular-shift implementation and exactly preserves loop count,
anchor lengths, cis span, and chromosome allocation.
"""

from __future__ import annotations
import argparse
import gzip
import hashlib
import json
import math
import os
import sys
import time
import traceback
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPOSITORY_ROOT = Path(__file__).resolve().parents[3]
PROJECT = (
    REPOSITORY_ROOT / "data/pan_cancer_hic_analysis/3_type_patient/0.analysis/3.loop/"
    "3.loop_annotation_gene"
)
CANCERS = ["BRCA", "LAML", "NSCLC"]
SEED = 20260831
PROGRAMS = [
    "Apoptosis",
    "Cell_cycle",
    "Chromosome_segregation",
    "DNA_repair",
    "DNA_replication",
    "Immune_response",
    "Metabolic_process",
]
WINDOW = 100000
INPUTS = {
    "BRCA": {
        "loop": PROJECT / "BRCA_diff_23chr_merged.consensus_ge3.sig.bedpe",
        "annotation": Path("reference/gtf_new.bed"),
        "deg": Path(
            "data/tcga_gtex/brca/limma_result/brca_limma_deg_filtered_annotated.csv"
        ),
        "loop_deg": PROJECT / "BRCA/BRCA_diff_deg_matched_results.csv",
        "associated": PROJECT / "BRCA/BRCA_diff_associated.genes.bed",
        "extracted": PROJECT / "BRCA/BRCA_diff_associated.genes.extracted.bed",
    },
    "LAML": {
        "loop": PROJECT / "LAML_diff_23chr_merged.consensus_ge3.sig.bedpe",
        "annotation": Path("reference/hg38_ucsc.bed"),
        "deg": Path(
            "data/tcga_gtex/laml/limma_result/laml_limma_deg_filtered_annotated.csv"
        ),
        "loop_deg": PROJECT / "LAML/LAML_diff_deg_matched_results.csv",
        "associated": PROJECT / "LAML/LAML_diff_associated.genes.bed",
        "extracted": PROJECT / "LAML/LAML_diff_associated.genes.extracted.bed",
    },
    "NSCLC": {
        "loop": PROJECT / "NSCLC_diff_23chr_merged.consensus_ge3.sig.filtered.bedpe",
        "annotation": Path("reference/gtf_new.bed"),
        "deg": Path(
            "data/tcga_gtex/luad/limma_result/luad_limma_deg_filtered_annotated.csv"
        ),
        "loop_deg": PROJECT / "NSCLC/NSCLC_diff_deg_matched_results.csv",
        "associated": PROJECT / "NSCLC/NSCLC_diff_associated.genes.bed",
        "extracted": PROJECT / "NSCLC/NSCLC_diff_associated.genes.extracted.bed",
    },
}
PROGRAM_MAP = REPOSITORY_ROOT / "reference/go_program_gene_map.csv"
# hg38 canonical sizes (UCSC). Used only as circular coordinate bounds.
CHROM_SIZES = {
    "chr1": 248956422,
    "chr2": 242193529,
    "chr3": 198295559,
    "chr4": 190214555,
    "chr5": 181538259,
    "chr6": 170805979,
    "chr7": 159345973,
    "chr8": 145138636,
    "chr9": 138394717,
    "chr10": 133797422,
    "chr11": 135086622,
    "chr12": 133275309,
    "chr13": 114364328,
    "chr14": 107043718,
    "chr15": 101991189,
    "chr16": 90338345,
    "chr17": 83257441,
    "chr18": 80373285,
    "chr19": 58617616,
    "chr20": 64444167,
    "chr21": 46709983,
    "chr22": 50818468,
    "chrX": 156040895,
    "chrY": 57227415,
}


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def symbols(df):
    for c in ["external_gene_name", "SYMBOL", "Genes", "gene", "gene_name"]:
        if c in df:
            return df[c].dropna().astype(str).str.strip()
    raise ValueError(f"No gene column in {list(df)}")


def load_annotation(path):
    d = pd.read_csv(path, sep="\t", dtype=str)
    d = d[d["type"].eq("gene")] if "type" in d else d
    d = d[d.gene_name.notna() & ~d.gene_name.isin(["", "NA"])].copy()
    d["start"] = d.start.astype(int)
    d["end"] = d.end.astype(int)
    d["chrom"] = d.seqnames.map(
        lambda x: x if str(x).startswith("chr") else "chr" + str(x)
    )
    d["tss"] = np.where(d.strand.eq("+"), d.start, d.end)
    # Same mapping behavior as original: duplicate gene names remain in the TSS index.
    by = {
        c: (g.tss.to_numpy(int), g.gene_name.astype(str).to_numpy())
        for c, g in d.sort_values("tss").groupby("chrom")
        if c in CHROM_SIZES
    }
    gene_chrom = d.drop_duplicates("gene_name").set_index("gene_name").chrom.to_dict()
    dup = int(d.gene_name.duplicated().sum())
    return by, gene_chrom, dup


def read_loops(path):
    rows = []
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            x = line.split()
            if len(x) < 12:
                continue
            c1 = x[0] if x[0].startswith("chr") else "chr" + x[0]
            c2 = x[3] if x[3].startswith("chr") else "chr" + x[3]
            rows.append((c1, int(x[1]), int(x[2]), c2, int(x[4]), int(x[5])))
    return pd.DataFrame(rows, columns=["chr1", "x1", "x2", "chr2", "y1", "y2"])


def real_genes_from_associated(path):
    d = pd.read_csv(path, sep="\t", dtype=str)
    out = set()
    for c in ["anchor1_genes", "anchor2_genes"]:
        for s in d[c].dropna():
            if s != ".":
                out.update(
                    x.strip()
                    for x in s.replace("，", ",").rstrip("。").rstrip(".").split(",")
                    if x.strip()
                )
    return out


def loop_degree(path):
    d = pd.read_csv(path, sep="\t", dtype=str)
    z = defaultdict(int)
    for _, r in d.iterrows():
        gs = set()
        for c in ["anchor1_genes", "anchor2_genes"]:
            s = r[c]
            if pd.notna(s) and s != ".":
                gs.update(
                    x.strip()
                    for x in str(s)
                    .replace("，", ",")
                    .rstrip("。")
                    .rstrip(".")
                    .split(",")
                    if x.strip()
                )
        for g in gs:
            z[g] += 1
    return z


def qbin(s, q=5):
    try:
        return pd.qcut(
            s.rank(method="first"), q, labels=False, duplicates="drop"
        ).astype(int)
    except:
        return pd.Series(np.zeros(len(s), int), index=s.index)


def prepare():
    data = {}
    audits = []
    for c in CANCERS:
        x = INPUTS[c]
        deg = pd.read_csv(x["deg"])
        gc = symbols(deg).name
        deg = deg.rename(columns={gc: "gene"})
        fc = next(
            k for k in ["log2FoldChange", "log2FC", "log2FC(Tumor/Control)"] if k in deg
        )
        sig = next(
            (k for k in ["padj", "FDR", "adj.P.Val", "pvalue", "PValue"] if k in deg),
            None,
        )
        deg = deg[deg.gene.notna() & deg.gene.astype(str).ne("")].copy()
        deg.gene = deg.gene.astype(str).str.strip()
        dup_deg = int(deg.gene.duplicated().sum())
        deg = deg.sort_values(sig if sig else fc).drop_duplicates("gene")
        ann, gchrom, dup_ann = load_annotation(x["annotation"])
        deg["direction"] = np.where(pd.to_numeric(deg[fc]) >= 0, "Up", "Down")
        deg["absfc_bin"] = qbin(pd.to_numeric(deg[fc]).abs())
        degree = loop_degree(x["associated"])
        deg["chrom"] = deg.gene.map(gchrom).fillna("unmapped")
        deg["opportunity_bin"] = deg.gene.map(
            lambda g: (
                0
                if degree.get(g, 0) == 0
                else 1 if degree[g] == 1 else 2 if degree[g] <= 4 else 3
            )
        )
        existing = set(symbols(pd.read_csv(x["loop_deg"])))
        extracted = real_genes_from_associated(x["associated"])
        recomputed = set(deg.gene) & extracted
        loops = read_loops(x["loop"])
        data[c] = {
            "deg": deg,
            "fc": fc,
            "sig": sig,
            "ann": ann,
            "gchrom": gchrom,
            "real": existing,
            "recomputed": recomputed,
            "extracted": extracted,
            "loops": loops,
            "degree": degree,
        }
        audits.append(
            {
                "cancer": c,
                "complete_DEG_n": len(deg),
                "real_loop_DEG_n": len(existing),
                "recomputed_loop_DEG_n": len(recomputed),
                "existing_vs_recomputed_equal": existing == recomputed,
                "missing_existing_in_recomputed": len(existing - recomputed),
                "extra_recomputed": len(recomputed - existing),
                "DEG_duplicate_rows": dup_deg,
                "annotation_duplicate_gene_rows": dup_ann,
                "DEG_gene_without_annotation_chrom": int(
                    deg.chrom.eq("unmapped").sum()
                ),
                "gene_col": gc,
                "log2FC_col": fc,
                "significance_col": sig,
            }
        )
    pmap = pd.read_csv(PROGRAM_MAP)
    psets = {p: set(pmap.loc[pmap.program.eq(p), "gene"].astype(str)) for p in PROGRAMS}
    onc = set().union(*psets.values())
    return data, pmap, psets, onc, pd.DataFrame(audits)


def metrics(gs, programs, bg_rates):
    n = len(gs)
    out = {}
    for p, s in programs.items():
        h = len(gs & s)
        prop = h / n if n else 0.0
        score = prop / bg_rates[p] if bg_rates[p] > 0 else np.nan
        out[p] = (h, prop, score, math.log2(score) if score > 0 else -np.inf)
    return out


def save_gz(df, path):
    df.to_csv(
        path, sep="\t", index=False, compression={"method": "gzip", "compresslevel": 6}
    )


def gene_null(data, psets, onc, bg_rates, B, rng):
    pools = {}
    needs = {}
    for c in CANCERS:
        d = data[c]["deg"]
        key = list(zip(d.direction, d.absfc_bin, d.chrom))
        pools[c] = defaultdict(list)
        for g, k in zip(d.gene, key):
            pools[c][k].append(g)
        needs[c] = defaultdict(int)
        rd = d[d.gene.isin(data[c]["real"])]
        for k in zip(rd.direction, rd.absfc_bin, rd.chrom):
            needs[c][k] += 1
    rows = []
    prows = []
    allsets = {"Pan_oncogenic": onc, **psets}
    for i in range(B):
        ss = {}
        fallback = 0
        for c in CANCERS:
            chosen = []
            for k, n in needs[c].items():
                cand = pools[c][k]
                if len(cand) < n:
                    raise RuntimeError(
                        f"impossible exact stratum {c} {k}: {len(cand)}<{n}"
                    )
                chosen.extend(rng.choice(cand, n, replace=False).tolist())
            ss[c] = set(chosen)
        common = set.intersection(*ss.values())
        mm = metrics(common, allsets, bg_rates)
        h, pr, s, lg = mm["Pan_oncogenic"]
        rows.append(
            {
                "iteration": i + 1,
                "BRCA_random_DEG_n": len(ss["BRCA"]),
                "LAML_random_DEG_n": len(ss["LAML"]),
                "NSCLC_random_DEG_n": len(ss["NSCLC"]),
                "intersection_n": len(common),
                "oncogenic_hits": h,
                "hit_proportion": pr,
                "score": s,
                "log2_score": lg,
                "empty_intersection": len(common) == 0,
                "fallback_assignments": fallback,
            }
        )
        for p in PROGRAMS:
            h, pr, s, lg = mm[p]
            prows.append(
                {
                    "iteration": i + 1,
                    "program": p,
                    "hits": h,
                    "proportion": pr,
                    "score": s,
                    "log2_score": lg,
                    "empty_intersection": len(common) == 0,
                }
            )
        if (i + 1) % 250 == 0:
            save_gz(pd.DataFrame(rows), HERE / "gene_matched_null_iterations.tsv.gz")
    save_gz(pd.DataFrame(rows), HERE / "gene_matched_null_iterations.tsv.gz")
    save_gz(pd.DataFrame(prows), HERE / "gene_matched_7_program_iterations.tsv.gz")
    return pd.DataFrame(rows), pd.DataFrame(prows)


def shifted_gene_set(cdat, rng):
    """Chromosome-wise circular shift, then the original TSS +/-100 kb annotation."""
    genes = set()
    success = 0
    loops = cdat["loops"]
    offsets = {}
    # All observed inputs are cis; retain a general trans path with independent chrom offsets.
    for chrom in sorted(set(loops.chr1) | set(loops.chr2)):
        if chrom in CHROM_SIZES:
            offsets[chrom] = int(rng.integers(0, CHROM_SIZES[chrom]))
    # Annotate shifted anchors exactly using circular membership of TSS in [start-W,end+W].
    hit_loop = np.zeros(len(loops), bool)
    for side, (cc, aa, bb) in enumerate([("chr1", "x1", "x2"), ("chr2", "y1", "y2")]):
        for chrom, ix in loops.groupby(cc).groups.items():
            if chrom not in cdat["ann"] or chrom not in CHROM_SIZES:
                continue
            ids = np.asarray(list(ix), int)
            L = CHROM_SIZES[chrom]
            off = offsets[chrom]
            orig_start = loops.loc[ids, aa].to_numpy(np.int64)
            lengths = loops.loc[ids, bb].to_numpy(np.int64) - orig_start
            starts = (orig_start + off) % L
            ends = starts + lengths
            tss, names = cdat["ann"][chrom]
            inv = (tss - off) % L
            # Union gene collection via inverse-shifted TSS and vectorized interval lookup.
            # Three copies make boundary-wrapped intervals ordinary linear intervals.
            st = np.concatenate((starts - L, starts, starts + L))
            en = np.concatenate((ends - L, ends, ends + L))
            order = np.argsort(st)
            st = st[order]
            en = en[order]
            # Query each gene against expanded circular intervals; distance on the circle to anchor interval.
            pos = np.searchsorted(st, inv + WINDOW, side="right") - 1
            ok = np.zeros(len(inv), bool)
            valid = pos >= 0
            ok[valid] = en[pos[valid]] + WINDOW >= inv[valid]
            genes.update(names[ok].tolist())
            # Per-loop success count: whether either shifted anchor has >=1 TSS in its window.
            ts = np.sort(tss)
            counts = np.zeros(len(ids), int)
            for delta in (-L, 0, L):
                lo = starts - WINDOW + delta
                hi = ends + WINDOW + delta
                counts += np.searchsorted(ts, hi, "right") - np.searchsorted(
                    ts, lo, "left"
                )
            hit_loop[ids] |= counts > 0
    return genes, int(hit_loop.sum()), offsets


def loop_null(data, psets, onc, bg_rates, B, rng):
    rows = []
    prows = []
    allsets = {"Pan_oncogenic": onc, **psets}
    first_offsets = []
    for i in range(B):
        sets = {}
        succ = {}
        gene_n = {}
        for c in CANCERS:
            gs, su, offs = shifted_gene_set(data[c], rng)
            gene_n[c] = len(gs)
            sets[c] = gs & set(data[c]["deg"].gene)
            succ[c] = su
            if i == 0:
                first_offsets += [
                    {"cancer": c, "chromosome": k, "offset_bp": v}
                    for k, v in offs.items()
                ]
        common = set.intersection(*sets.values())
        mm = metrics(common, allsets, bg_rates)
        h, pr, s, lg = mm["Pan_oncogenic"]
        row = {"iteration": i + 1}
        for c in CANCERS:
            row.update(
                {
                    f"{c}_random_loop_n": len(data[c]["loops"]),
                    f"{c}_annotated_loop_n": succ[c],
                    f"{c}_loop_gene_n": gene_n[c],
                    f"{c}_loop_DEG_n": len(sets[c]),
                }
            )
        row.update(
            {
                "intersection_n": len(common),
                "oncogenic_hits": h,
                "hit_proportion": pr,
                "score": s,
                "log2_score": lg,
                "empty_intersection": len(common) == 0,
            }
        )
        rows.append(row)
        for p in PROGRAMS:
            h, pr, s, lg = mm[p]
            prows.append(
                {
                    "iteration": i + 1,
                    "program": p,
                    "hits": h,
                    "proportion": pr,
                    "score": s,
                    "log2_score": lg,
                    "empty_intersection": len(common) == 0,
                }
            )
        if (i + 1) % 100 == 0:
            save_gz(pd.DataFrame(rows), HERE / "loop_level_null_iterations.tsv.gz")
    pd.DataFrame(first_offsets).to_csv(
        HERE / "first_loop_permutation_offsets.tsv", sep="\t", index=False
    )
    save_gz(pd.DataFrame(rows), HERE / "loop_level_null_iterations.tsv.gz")
    save_gz(pd.DataFrame(prows), HERE / "loop_level_7_program_iterations.tsv.gz")
    return pd.DataFrame(rows), pd.DataFrame(prows)


def summarize(model, df, obs):
    x = df.score.replace([np.inf, -np.inf], np.nan).dropna()
    exceed = int((x >= obs).sum())
    sd = x.std(ddof=1)
    return {
        "null_model": model,
        "S_observed": obs,
        "null_mean": x.mean(),
        "null_median": x.median(),
        "null_2.5pct": x.quantile(0.025),
        "null_97.5pct": x.quantile(0.975),
        "observed_over_null_mean": obs / x.mean(),
        "observed_minus_null_mean": obs - x.mean(),
        "z_score": (obs - x.mean()) / sd if sd > 0 else np.nan,
        "null_ge_observed": exceed,
        "empirical_P": (1 + exceed) / (1 + len(x)),
        "valid_iterations": len(x),
        "empty_intersections": int(df.empty_intersection.sum()),
        "empty_fraction": df.empty_intersection.mean(),
        "nonempty_sensitivity_n": int((~df.empty_intersection).sum()),
    }


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / (np.arange(n) + 1))[::-1])[::-1]
    return np.minimum(q, 1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--iterations", type=int, default=10000)
    ap.add_argument(
        "--model", choices=["all", "gene", "loop", "summarize"], default="all"
    )
    a = ap.parse_args()
    HERE.mkdir(exist_ok=True)
    log = open(HERE / "run_J_convergence_analysis.log", "a", buffering=1)
    sys.stdout = sys.stderr = log
    print(f"\nSTART {time.ctime()} args={vars(a)}")
    data, pmap, psets, onc, audit = prepare()
    audit.to_csv(HERE / "input_and_mapping_audit.tsv", sep="\t", index=False)
    dsets = {c: set(data[c]["deg"].gene) for c in CANCERS}
    dcommon = set.intersection(*dsets.values())
    robs = set.intersection(*(data[c]["real"] for c in CANCERS))
    programs = {"Pan_oncogenic": onc, **psets}
    bg_rates = {p: len(dcommon & s) / len(dcommon) for p, s in programs.items()}
    obs = metrics(robs, programs, bg_rates)
    observed = []
    for p in programs:
        h, pr, s, lg = obs[p]
        observed.append(
            {
                "set_or_program": p,
                "D_common_n": len(dcommon),
                "C_observed_n": len(robs),
                "background_hits": len(dcommon & programs[p]),
                "background_proportion": bg_rates[p],
                "observed_hits": h,
                "observed_proportion": pr,
                "S_observed": s,
                "log2_S_observed": lg,
                "program_gene_n": len(programs[p]),
            }
        )
    pd.DataFrame(observed).to_csv(
        HERE / "observed_set_summary.tsv", sep="\t", index=False
    )
    # Existing common set is the intersection used by 6.upset and 7.4_type_gene_go.r.
    existing_common = PROJECT / "GO/common_specific_gene_lists/Common_loop_DEG.txt"
    ex = (
        set(x.strip() for x in open(existing_common) if x.strip())
        if existing_common.exists()
        else set()
    )
    qc = {
        "D_common_n": len(dcommon),
        "C_observed_n": len(robs),
        "C_observed_oncogenic_n": len(robs & onc),
        "oncogenic_union_n": len(onc),
        "program_union_is_deduplicated": len(onc) == len(set(onc)),
        "C_observed_equals_existing_common": robs == ex,
        "existing_common_n": len(ex),
        "all_real_files_equal_recomputed": bool(
            audit.existing_vs_recomputed_equal.all()
        ),
    }
    with open(HERE / "quality_control.json", "w") as f:
        json.dump(qc, f, indent=2)
    manifest = []
    for c in CANCERS:
        for role, p in INPUTS[c].items():
            manifest.append(
                {
                    "cancer": c,
                    "role": role,
                    "path": str(p),
                    "size_bytes": p.stat().st_size,
                    "sha256": sha256(p),
                    "selection_basis": "directly referenced by original scripts/current output",
                }
            )
    manifest.append(
        {
            "cancer": "ALL",
            "role": "seven_program_gene_map",
            "path": str(PROGRAM_MAP),
            "size_bytes": PROGRAM_MAP.stat().st_size,
            "sha256": sha256(PROGRAM_MAP),
            "selection_basis": "actual export used by existing I/pathway-convergence analysis",
        }
    )
    if existing_common.exists():
        manifest.append(
            {
                "cancer": "ALL",
                "role": "existing_three_cancer_common_loop_DEG_QC",
                "path": str(existing_common),
                "size_bytes": existing_common.stat().st_size,
                "sha256": sha256(existing_common),
                "selection_basis": "written by 7.4_type_gene_go.r and used only for equality QC",
            }
        )
    pd.DataFrame(manifest).to_csv(
        HERE / "input_file_manifest.tsv", sep="\t", index=False
    )
    params = {
        "seed": SEED,
        "iterations": a.iterations,
        "association_window_bp": WINDOW,
        "target_window_not_used_for_associated_DEG_logic": 1000,
        "empty_intersection_primary": "hits=0, proportion=0, score=0; retained in empirical distribution",
        "sensitivity": "statistics additionally record nonempty iteration count",
        "gene_null_matching": ["direction", "absolute log2FC quintile", "chromosome"],
        "loop_null": "independent chromosome-wise circular shift per cancer and iteration; same offset for both anchors; hg38 canonical chromosome bounds",
        "program_map": str(PROGRAM_MAP),
        "programs": PROGRAMS,
        "expression_matching": "not available: complete DEG inputs contain only gene, log2FC, pvalue, padj",
        "local_loop_opportunity_matching": "not used: the only available per-gene degree is calculated from the tested real differential loops and is therefore outcome-defining; a pilot correctly detected a degenerate null when it was included",
        "excluded_regions": "none in original annotation scripts; therefore none added",
    }
    with open(HERE / "analysis_parameters.yaml", "w") as f:
        for k, v in params.items():
            f.write(f"{k}: {json.dumps(v,ensure_ascii=False)}\n")
    rng = np.random.default_rng(SEED)
    gn = gp = ln = lp = None
    if a.model in ["all", "gene"]:
        gn, gp = gene_null(data, psets, onc, bg_rates, a.iterations, rng)
    if a.model in ["all", "loop"]:
        ln, lp = loop_null(data, psets, onc, bg_rates, a.iterations, rng)
    if gn is None and (HERE / "gene_matched_null_iterations.tsv.gz").exists():
        gn = pd.read_csv(HERE / "gene_matched_null_iterations.tsv.gz", sep="\t")
    if gp is None and (HERE / "gene_matched_7_program_iterations.tsv.gz").exists():
        gp = pd.read_csv(HERE / "gene_matched_7_program_iterations.tsv.gz", sep="\t")
    if ln is None and (HERE / "loop_level_null_iterations.tsv.gz").exists():
        ln = pd.read_csv(HERE / "loop_level_null_iterations.tsv.gz", sep="\t")
    if lp is None and (HERE / "loop_level_7_program_iterations.tsv.gz").exists():
        lp = pd.read_csv(HERE / "loop_level_7_program_iterations.tsv.gz", sep="\t")
    if gn is None or ln is None:
        raise RuntimeError(
            "Both null-model result files are required for summarization"
        )
    stats = pd.DataFrame(
        [
            summarize("DEG-matched permutation null", gn, obs["Pan_oncogenic"][2]),
            summarize("Loop-level permutation null", ln, obs["Pan_oncogenic"][2]),
        ]
    )
    stats.to_csv(HERE / "Figure_J_statistics.tsv", sep="\t", index=False)
    sr = []
    for model, x in [
        ("DEG-matched permutation null", gp),
        ("Loop-level permutation null", lp),
    ]:
        for p in PROGRAMS:
            z = x[x.program.eq(p)]
            q = summarize(
                model,
                z.rename(columns={"empty_intersection": "empty_intersection"}),
                obs[p][2],
            )
            q["program"] = p
            q["observed_hits"] = obs[p][0]
            q["observed_proportion"] = obs[p][1]
            sr.append(q)
    supp = pd.DataFrame(sr)
    supp["empirical_P_BH"] = supp.groupby("null_model").empirical_P.transform(
        lambda x: bh(x)
    )
    supp.to_csv(HERE / "Supplementary_7_program_statistics.csv", index=False)
    print("COMPLETE", time.ctime(), qc)
    log.close()


if __name__ == "__main__":
    try:
        main()
    except Exception:
        traceback.print_exc()
        raise
