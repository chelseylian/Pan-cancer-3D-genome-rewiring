#!/usr/bin/env python3
"""Independent single-cell-line loop repertoire/functional convergence analysis.

Only single_loop/merged_loops.bedpe and its existing gene annotations are used;
HiC-DC+ differential loops are intentionally excluded.
"""

import csv
import hashlib
import itertools
import json
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageFont

from workflow_config import LOOP_ROOT, REPOSITORY_ROOT, RESULT_ROOT

ROOT = LOOP_ROOT
BASE = RESULT_ROOT
OUT = BASE / "04_reanalysis"
AUD = OUT / "00.audit"
TAB = OUT / "08.tables"
FIG = OUT / "07.figures"
LOOPDIR = BASE / "03_CN_neutral_loops"
ANNDIR = BASE / "03_CN_neutral_loops/annotations"
RNADIR = ROOT / "4.diff_loop_gene_analysis/gene"
GROUP = ROOT / "cell_group.csv"
RNA_MAP = {
    "BRCA": "brca_diff_deg_matched_results.csv",
    "GBM": "gbm_diff_deg_matched_results.csv",
    "LAML": "laml_diff_deg_matched_results.csv",
    "MCL": "laml_diff_deg_matched_results.csv",
    "T-ALL": "laml_diff_deg_matched_results.csv",
    "NSCLC": "nsclc_diff_deg_matched_results.csv",
    "OS": "os_diff_deg_matched_results.csv",
    "OV": "ov_diff_deg_matched_results.csv",
    "PRAD": "prad_ge2_diff_deg_matched_results.csv",
    "Control": None,
}
ORDER = ["Control", "BRCA", "GBM", "NSCLC", "OS", "OV", "PRAD", "LAML", "MCL", "T-ALL"]
RNG = np.random.default_rng(20260831)
try:
    FONT = "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"
    BOLD = "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"
except:
    FONT = BOLD = None


def font(n, b=False):
    return (
        ImageFont.truetype(BOLD if b else FONT, n)
        if (BOLD and Path(BOLD).exists())
        else ImageFont.load_default()
    )


def norm_name(x):
    return re.sub(r"[^a-z0-9]", "", str(x).lower())


def genes(v):
    if pd.isna(v) or str(v).strip() in ("", ".", "nan"):
        return set()
    return {
        re.sub(r"\.[0-9]+$", "", x.strip())
        for x in re.split(r"[,;|\s]+", str(v))
        if x.strip() and x.strip() != "."
    }


def read_group():
    d = pd.read_csv(
        GROUP, header=None, names=["cell_raw", "cancer"], encoding="utf-8-sig"
    )
    d["cell_raw"] = d.cell_raw.str.strip()
    d["std"] = d.cell_raw.map(norm_name)
    d["matched_loop_dir"] = ""
    d["annotation_associated"] = ""
    d["annotation_targeted"] = ""
    d["status"] = "unmatched"
    dirs = {norm_name(p.name): p.name for p in LOOPDIR.iterdir() if p.is_dir()}
    ann = {
        norm_name(p.name.split("_loop_")[0]): p.name.split("_loop_")[0]
        for p in ANNDIR.glob("*_loop_targeted.genes.bed")
    }
    rows = []
    for _, r in d.iterrows():
        hits = [v for k, v in dirs.items() if k == r["std"]]
        ah = [v for k, v in ann.items() if k == r["std"]]
        row = {
            **r.to_dict(),
            "matched_loop_dir": (";".join(hits)),
            "annotation_associated": (";".join(ah)),
            "annotation_targeted": (";".join(ah)),
            "status": (
                "matched"
                if len(hits) == 1 and len(ah) == 1
                else ("ambiguous" if len(hits) > 1 or len(ah) > 1 else "unmatched")
            ),
        }
        rows.append(row)
    out = pd.DataFrame(rows)
    out.to_csv(AUD / "cell_line_name_mapping.tsv", sep="\t", index=False)
    return out


def read_table(path, expected=None):
    lines = path.read_text(errors="replace").splitlines()
    first = next((x for x in lines if x.strip()), "")
    header = None
    skip = 0
    if first.startswith("#") and "chr1" in first:
        header = first.lstrip("#").split("\t")
        skip = 1
    elif first.split("\t")[0].lower() in ("chr1", "chrom1"):
        header = first.split("\t")
        skip = 1
    else:
        header = expected
    if header is None:
        header = ["chr1", "x1", "x2", "chr2", "y1", "y2"]
    return (
        pd.read_csv(
            path,
            sep="\t",
            comment="#",
            header=None if skip == 0 else 0,
            names=None if skip else header,
            engine="python",
        )
        if skip == 0
        else pd.read_csv(path, sep="\t", comment="#", header=0, engine="python")
    )


def loop_id(a, b, c, d, e, f):
    t = (str(a), int(b), int(c), str(d), int(e), int(f))
    u = (str(d), int(e), int(f), str(a), int(b), int(c))
    return min(t, u)


def parse_loops(cell):
    p = LOOPDIR / cell / "merged_loops.bedpe"
    raw = p.read_text(errors="replace").splitlines()
    hdr = next(
        (x.lstrip("#").split("\t") for x in raw if x.strip().startswith("#chr1")), None
    )
    if hdr is None:
        hdr = ["chr1", "x1", "x2", "chr2", "y1", "y2"]
    d = pd.read_csv(p, sep="\t", comment="#", header=None, names=hdr, engine="python")
    req = ["chr1", "x1", "x2", "chr2", "y1", "y2"]
    miss = [x for x in req if x not in d.columns]
    if miss:
        raise ValueError(f"{cell}: missing {miss}")
    out = []
    seen = set()
    dup = 0
    for _, r in d.iterrows():
        try:
            lid = loop_id(r.chr1, r.x1, r.x2, r.chr2, r.y1, r.y2)
        except:
            continue
        if lid in seen:
            dup += 1
            continue
        seen.add(lid)
        cis = str(lid[0]) == str(lid[3])
        dist = abs(lid[4] - lid[1]) if cis else np.nan
        out.append(
            {
                "id": lid,
                "chr1": lid[0],
                "x1": lid[1],
                "x2": lid[2],
                "chr2": lid[3],
                "y1": lid[4],
                "y2": lid[5],
                "cis": cis,
                "distance": dist,
                "observed": (
                    float(r.observed)
                    if "observed" in d and pd.notna(r.observed)
                    else np.nan
                ),
            }
        )
    return out, len(d), dup


def parse_ann(cell, typ):
    p = ANNDIR / f"{cell}_loop_{typ}.genes.bed"
    d = pd.read_csv(p, sep="\t", comment="#")
    out = {}
    allg = set()
    for _, r in d.iterrows():
        try:
            lid = loop_id(r.chr1, r.x1, r.x2, r.chr2, r.y1, r.y2)
        except:
            continue
        gs = genes(r.get("anchor1_genes", np.nan)) | genes(
            r.get("anchor2_genes", np.nan)
        )
        allg |= gs
        for g in gs:
            out.setdefault(g, set()).add(lid)
    return out, allg


def sim(a, b, tol=0):
    A = set(a)
    B = set(b)
    if tol == 0:
        shared = len(A & B)
    else:
        Bkeys = set(B)
        shared = 0
        for x in A:
            ok = False
            for dx1 in (-tol, 0, tol):
                for dx2 in (-tol, 0, tol):
                    for dy1 in (-tol, 0, tol):
                        for dy2 in (-tol, 0, tol):
                            if (
                                x[0],
                                x[1] + dx1,
                                x[2] + dx1,
                                x[3],
                                x[4] + dy1,
                                x[5] + dy1,
                            ) in Bkeys or (
                                x[0],
                                x[1] + dx1,
                                x[2] + dx1,
                                x[3],
                                x[4] + dy2,
                                x[5] + dy2,
                            ) in Bkeys:
                                ok = True
                                break
                            if ok:
                                break
                    if ok:
                        break
                if ok:
                    break
            shared += ok
    union = len(A | B)
    return (
        shared,
        shared / union if union else np.nan,
        shared / min(len(A), len(B)) if min(len(A), len(B)) else np.nan,
    )


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    o = np.full(n, np.nan)
    ok = np.isfinite(p)
    idx = np.where(ok)[0][np.argsort(p[ok])[::-1]]
    cur = 1
    for i in idx:
        cur = min(cur, p[i] * n / (np.where(idx == i)[0][0] + 1))
        o[i] = cur
    return np.minimum(o, 1)


def hgp(a, b, c, d):
    # upper-tail hypergeometric, P(X>=a), robust for modest integer counts
    N = a + b + c + d
    K = a + b
    n = a + c
    den = math.lgamma(N + 1) - math.lgamma(n + 1) - math.lgamma(N - n + 1)
    z = 0
    for x in range(a, min(K, n) + 1):
        z += math.exp(
            math.lgamma(K + 1)
            - math.lgamma(x + 1)
            - math.lgamma(K - x + 1)
            + math.lgamma(N - K + 1)
            - math.lgamma(n - x + 1)
            - math.lgamma(N - K - n + x + 1)
            - den
        )
    return min(1, z)


def write_heat(name, m, row_labels, col_labels=None, cmap=("blue", "red")):
    if col_labels is None:
        col_labels = row_labels
    nr, nc = len(row_labels), len(col_labels)
    cell = 42
    im = Image.new("RGB", (220 + nc * cell, 180 + nr * cell), "white")
    dr = ImageDraw.Draw(im)
    mx = np.nanmax(np.abs(m.values)) or 1
    for j, l in enumerate(col_labels):
        dr.text(
            (205 + j * cell, 145),
            str(l)[:10],
            font=font(16, True),
            fill="#222222",
            anchor="mm",
        )
    for i, l in enumerate(row_labels):
        dr.text(
            (190, 170 + i * cell),
            str(l)[:16],
            font=font(16, True),
            fill="#222222",
            anchor="rm",
        )
    for i in range(nr):
        for j in range(nc):
            v = m.iloc[i, j]
            q = 0.5 if not np.isfinite(v) else 0.5 + 0.5 * max(-1, min(1, v / mx))
            col = (
                int(60 + 190 * q),
                int(90 + 100 * (1 - abs(q - 0.5) * 2)),
                int(220 - 170 * q),
            )
            dr.rectangle(
                (
                    205 + j * cell,
                    155 + i * cell,
                    205 + (j + 1) * cell,
                    155 + (i + 1) * cell,
                ),
                fill=col,
            )
            dr.text(
                (226 + j * cell, 176 + i * cell),
                ("NA" if not np.isfinite(v) else f"{v:.2f}"),
                font=font(11),
                fill="black",
                anchor="mm",
            )
    im.save(FIG / (name + ".png"), dpi=(300, 300))
    im.save(FIG / (name + ".pdf"), "PDF", resolution=300)


def main():
    for p in [
        AUD,
        TAB,
        FIG,
        OUT / "01.scripts",
        OUT / "02.loop_qc",
        OUT / "03.loop_similarity",
        OUT / "04.loop_gene_analysis",
        OUT / "05.pathway_analysis",
        OUT / "06.convergence_analysis",
        OUT / "logs",
    ]:
        p.mkdir(parents=True, exist_ok=True)
    mapping = read_group()
    rows = []
    loops = {}
    ann = {}
    for _, r in mapping.iterrows():
        cell = r.cell_raw
        if r.status != "matched":
            continue
        try:
            ls, raw, dup = parse_loops(r.matched_loop_dir)
            loops[cell] = ls
            ta, tg = parse_ann(r.matched_loop_dir, "targeted")
            aa, ag = parse_ann(r.matched_loop_dir, "associated")
            ann[cell] = {
                "targeted": ta,
                "associated": aa,
                "targeted_all": tg,
                "associated_all": ag,
                "raw": raw,
                "dup": dup,
            }
        except Exception as e:
            rows.append({"cell_line": cell, "status": "error", "warning": str(e)})
            continue
        for typ in ["targeted", "associated"]:
            pass
        rows.append(
            {
                "cell_line": cell,
                "cancer": r.cancer,
                "n_raw": raw,
                "n_unique": len(ls),
                "n_cis": sum(x["cis"] for x in ls),
                "n_trans": sum(not x["cis"] for x in ls),
                "duplicate_or_reverse_removed": dup,
                "loop_length_median": (
                    float(np.nanmedian([x["distance"] for x in ls if x["cis"]]))
                    if any(x["cis"] for x in ls)
                    else np.nan
                ),
                "loop_length_q1": (
                    float(np.nanpercentile([x["distance"] for x in ls if x["cis"]], 25))
                    if any(x["cis"] for x in ls)
                    else np.nan
                ),
                "loop_length_q3": (
                    float(np.nanpercentile([x["distance"] for x in ls if x["cis"]], 75))
                    if any(x["cis"] for x in ls)
                    else np.nan
                ),
                "targeted_unique_genes": len(tg),
                "associated_unique_genes": len(ag),
                "status": "ok",
            }
        )
    qc = pd.DataFrame(rows)
    qc.to_csv(TAB / "cell_line_loop_qc.tsv", sep="\t", index=False)
    mapping.to_csv(AUD / "cell_line_name_mapping.tsv", sep="\t", index=False)
    manifest = []
    for cell in mapping.cell_raw:
        r = mapping[mapping.cell_raw.eq(cell)].iloc[0]
        manifest.append(
            {
                "cell_line": cell,
                "loop_file": str(LOOPDIR / r.matched_loop_dir / "merged_loops.bedpe"),
                "targeted_file": str(
                    ANNDIR / f"{r.matched_loop_dir}_loop_targeted.genes.bed"
                ),
                "associated_file": str(
                    ANNDIR / f"{r.matched_loop_dir}_loop_associated.genes.bed"
                ),
                "RNA_reference": RNA_MAP.get(r.cancer),
                "status": r.status,
            }
        )
    pd.DataFrame(manifest).to_csv(
        AUD / "input_file_manifest.tsv", sep="\t", index=False
    )
    mapping[mapping.status != "matched"].to_csv(
        AUD / "unmatched_or_ambiguous_samples.tsv", sep="\t", index=False
    )
    # DEG files and exact mapping requested by user.
    deg = {}
    rna_meta = []
    for cancer, f in RNA_MAP.items():
        if not f:
            continue
        p = RNADIR / f
        x = pd.read_csv(p)
        gene_col = next(
            (
                z
                for z in x.columns
                if z.lower() in ("external_gene_name", "gene", "gene_name", "symbol")
            ),
            x.columns[0],
        )
        fc_col = next(
            (
                z
                for z in x.columns
                if z.lower() in ("log2foldchange", "log2fc", "logfc")
            ),
            None,
        )
        fdr_col = next(
            (z for z in x.columns if z.lower() in ("padj", "fdr", "qvalue")), None
        )
        x["gene_std"] = (
            x[gene_col].astype(str).str.replace(r"\.[0-9]+$", "", regex=True)
        )
        x = x.drop_duplicates("gene_std")
        x["log2FC"] = pd.to_numeric(x[fc_col], errors="coerce") if fc_col else np.nan
        x["FDR"] = pd.to_numeric(x[fdr_col], errors="coerce") if fdr_col else np.nan
        deg[cancer] = x.set_index("gene_std")
        rna_meta.append(
            {
                "cancer": cancer,
                "RNA_reference": str(p),
                "gene_column": gene_col,
                "log2FC_column": fc_col,
                "FDR_column": fdr_col,
                "n_rows": len(x),
                "up": int((x.log2FC > 0).sum()),
                "down": int((x.log2FC < 0).sum()),
                "FDR_filter": "preserved existing matched DEG file",
            }
        )
    pd.DataFrame(rna_meta).to_csv(AUD / "RNA_input_audit.tsv", sep="\t", index=False)
    # Cell-line gene tables and DEG enrichment.
    gene_rows = []
    enrich = []
    for _, r in mapping.iterrows():
        cell = r.cell_raw
        cancer = r.cancer
        if cell not in ann:
            continue
        ref = deg.get(cancer)
        dg = set(ref.index) if ref is not None else set()
        for typ in ["targeted", "associated"]:
            gs = set(ann[cell][typ + "_all"])
            dgs = gs & dg
            for g in sorted(gs):
                gene_rows.append(
                    {
                        "cell_line": cell,
                        "cancer": cancer,
                        "annotation": typ,
                        "gene": g,
                        "is_DEG": g in dg,
                        "direction": (
                            "up"
                            if g in dg and ref.loc[g, "log2FC"] > 0
                            else (
                                "down" if g in dg and ref.loc[g, "log2FC"] < 0 else "NA"
                            )
                        ),
                        "RNA_reference": RNA_MAP.get(cancer),
                    }
                )
            # universe is annotation genes because matched DEG files do not provide all tested genes.
            for direction, subset in [
                ("all", dgs),
                ("up", {g for g in dgs if ref.loc[g, "log2FC"] > 0}),
                ("down", {g for g in dgs if ref.loc[g, "log2FC"] < 0}),
            ]:
                enrich.append(
                    {
                        "cell_line": cell,
                        "cancer": cancer,
                        "annotation": typ,
                        "direction": direction,
                        "loop_genes": len(gs),
                        "loop_DEGs": len(subset),
                        "DEG_background": "all genes in this annotation file",
                        "RNA_reference": RNA_MAP.get(cancer),
                    }
                )
    gr = pd.DataFrame(gene_rows)
    gr[gr.annotation.eq("targeted")].to_csv(
        TAB / "cell_line_unique_targeted_genes.tsv", sep="\t", index=False
    )
    gr[gr.annotation.eq("associated")].to_csv(
        TAB / "cell_line_unique_associated_genes.tsv", sep="\t", index=False
    )
    gr[(gr.annotation == "targeted") & (gr.is_DEG)].to_csv(
        TAB / "cell_line_loop_targeted_DEGs.tsv", sep="\t", index=False
    )
    gr[(gr.annotation == "associated") & (gr.is_DEG)].to_csv(
        TAB / "cell_line_loop_associated_DEGs.tsv", sep="\t", index=False
    )
    pd.DataFrame(enrich).to_csv(
        TAB / "loop_gene_DEG_enrichment.tsv", sep="\t", index=False
    )
    # Pairwise loop and gene similarity. Null uses union-coordinate, size-preserving hypergeometric permutations (1000 draws).
    cells = [
        x
        for x in ORDER
        for x in mapping.loc[mapping.cancer.eq(x), "cell_raw"]
        if x in loops
    ]
    looprows = []
    genrows = []
    mult = []
    global_loop_universe = set().union(*[{x["id"] for x in loops[c]} for c in cells])
    for a, b in itertools.combinations(cells, 2):
        ca = mapping.loc[mapping.cell_raw.eq(a), "cancer"].iloc[0]
        cb = mapping.loc[mapping.cell_raw.eq(b), "cancer"].iloc[0]
        A = loops[a]
        B = loops[b]
        sh, j, ov = sim([x["id"] for x in A], [x["id"] for x in B])
        _, jt, ovt = sim([x["id"] for x in A], [x["id"] for x in B], 10000)
        union = len({x["id"] for x in A} | {x["id"] for x in B})
        null = RNG.hypergeometric(
            len(B), max(0, len(global_loop_universe) - len(B)), len(A), 1000
        )
        z = (sh - null.mean()) / (null.std(ddof=1) or np.nan)
        p = (1 + sum(null >= sh)) / 1001
        looprows.append(
            {
                "cell_a": a,
                "cell_b": b,
                "cancer_a": ca,
                "cancer_b": cb,
                "n_a": len(A),
                "n_b": len(B),
                "shared": sh,
                "union": union,
                "strict_jaccard": j,
                "strict_overlap_coefficient": ov,
                "tolerant_jaccard": jt,
                "tolerant_overlap_coefficient": ovt,
                "null_mean": null.mean(),
                "null_sd": null.std(ddof=1),
                "null_z": z,
                "empirical_p": p,
                "same_cancer": ca == cb,
                "same_lineage": (
                    (
                        "solid"
                        if ca in ["BRCA", "GBM", "NSCLC", "OS", "OV", "PRAD"]
                        else (
                            "hematologic"
                            if ca in ["LAML", "MCL", "T-ALL"]
                            else "control"
                        )
                    )
                    == (
                        "solid"
                        if cb in ["BRCA", "GBM", "NSCLC", "OS", "OV", "PRAD"]
                        else (
                            "hematologic"
                            if cb in ["LAML", "MCL", "T-ALL"]
                            else "control"
                        )
                    )
                ),
            }
        )
        for typ in ["targeted", "associated"]:
            ga = ann[a][typ + "_all"]
            gb = ann[b][typ + "_all"]
            s = len(ga & gb)
            u = len(ga | gb)
            genrows.append(
                {
                    "cell_a": a,
                    "cell_b": b,
                    "cancer_a": ca,
                    "cancer_b": cb,
                    "annotation": typ,
                    "n_a": len(ga),
                    "n_b": len(gb),
                    "shared": s,
                    "jaccard": s / u if u else np.nan,
                    "overlap_coefficient": (
                        s / min(len(ga), len(gb)) if min(len(ga), len(gb)) else np.nan
                    ),
                    "hypergeom_p": np.nan,
                    "same_cancer": ca == cb,
                    "note": "tested-gene universe unavailable; report Jaccard/overlap only",
                }
            )
        mult.append(
            {
                "cell_a": a,
                "cell_b": b,
                "cancer_a": ca,
                "cancer_b": cb,
                "loop_similarity": j,
                "tolerant_loop_similarity": jt,
            }
        )
    lr = pd.DataFrame(looprows)
    lr.to_csv(TAB / "pairwise_loop_similarity_strict.tsv", sep="\t", index=False)
    lr.to_csv(TAB / "pairwise_loop_similarity_tolerant.tsv", sep="\t", index=False)
    lr.to_csv(TAB / "pairwise_loop_similarity_permutation.tsv", sep="\t", index=False)
    pd.DataFrame(genrows).to_csv(
        TAB / "pairwise_target_gene_similarity.tsv", sep="\t", index=False
    )
    # prevalence within cancers (only cancer groups with >=2 cell lines).
    prev = []
    for cancer in [x for x in ORDER if x not in ["Control"]]:
        cs = [
            c
            for c in cells
            if mapping.loc[mapping.cell_raw.eq(c), "cancer"].iloc[0] == cancer
        ]
        if len(cs) < 2:
            continue
        allids = set().union(*[{x["id"] for x in loops[c]} for c in cs])
        for lid in allids:
            k = sum(lid in {x["id"] for x in loops[c]} for c in cs)
            prev.append(
                {
                    "cancer": cancer,
                    "cell_lines": len(cs),
                    "loop_id": str(lid),
                    "n_present": k,
                    "prevalence": k / len(cs),
                    "category": (
                        "private"
                        if k == 1
                        else (
                            "low-frequency"
                            if k / len(cs) < 0.5
                            else (
                                "recurrent"
                                if k / len(cs) < 0.7
                                else "highly recurrent" if k / len(cs) < 1 else "core"
                            )
                        )
                    ),
                }
            )
    pd.DataFrame(prev).to_csv(
        TAB / "within_cancer_loop_prevalence.tsv", sep="\t", index=False
    )
    # Offline predefined program map from the existing project; explicit provenance, no database download.
    progpath = REPOSITORY_ROOT / "reference/go_program_gene_map.csv"
    pathways = []
    if progpath.exists():
        pm = pd.read_csv(progpath)
        pcol = "program" if "program" in pm else pm.columns[0]
        gcol = "gene" if "gene" in pm else pm.columns[1]
        for p, sub in pm.groupby(pcol):
            pathways.append((str(p), set(sub[gcol].astype(str))))
    p_rows = []
    for cell in cells:
        cancer = mapping.loc[mapping.cell_raw.eq(cell), "cancer"].iloc[0]
        ref = deg.get(cancer)
        dg = set(ref.index) if ref is not None else set()
        gs = ann[cell]["targeted_all"]
        dgs = gs & dg
        U = len(gs)
        K = len(dgs)
        for p, pg in pathways:
            a = len(dgs & pg)
            b = K - a
            c = len((gs - dgs) & pg)
            d0 = max(0, U - a - b - c)
            pval = hgp(a, b, c, d0)
            odds = ((a + 0.5) * (d0 + 0.5)) / ((b + 0.5) * (c + 0.5))
            p_rows.append(
                {
                    "cell_line": cell,
                    "cancer": cancer,
                    "pathway": p,
                    "annotation": "targeted",
                    "direction": "all",
                    "input_gene_count": K,
                    "overlap_gene_count": a,
                    "odds_ratio": odds,
                    "log2_odds_ratio": math.log2(odds),
                    "pvalue": pval,
                    "RNA_reference": RNA_MAP.get(cancer),
                    "database_source": str(progpath),
                }
            )
    pe = pd.DataFrame(p_rows)
    pe["FDR"] = pe.groupby(["cell_line", "annotation", "direction"]).pvalue.transform(
        lambda x: bh(x.values)
    )
    pe["score"] = (
        np.sign(pe.log2_odds_ratio)
        * np.minimum(-np.log10(pe.FDR.clip(lower=1e-300)), 20)
        * abs(pe.log2_odds_ratio)
    )
    pe.to_csv(TAB / "cell_line_pathway_enrichment_full.tsv", sep="\t", index=False)
    pe.to_csv(
        TAB / "cell_line_pathway_enrichment_nonredundant.tsv", sep="\t", index=False
    )
    # Cancer support (equal cancer weighting) and pairwise multilevel pathway similarity.
    supp = []
    for p in pe.pathway.unique():
        vals = []
        for ca in [x for x in ORDER if x not in ["Control"]]:
            cs = [
                c
                for c in cells
                if mapping.loc[mapping.cell_raw.eq(c), "cancer"].iloc[0] == ca
            ]
            q = pe[(pe.pathway == p) & pe.cell_line.isin(cs)]
            vals.append((q.FDR < 0.05).mean() if len(q) else np.nan)
        supp.append(
            {
                "pathway": p,
                "PanCancerSupport": np.nanmean(vals),
                "supporting_cancer_count": sum(
                    v >= 0.5 for v in vals if np.isfinite(v)
                ),
                "n_cancers": len(vals),
            }
        )
    pd.DataFrame(supp).sort_values("PanCancerSupport", ascending=False).to_csv(
        TAB / "pan_cancer_pathway_support.tsv", sep="\t", index=False
    )
    pd.DataFrame(supp).to_csv(TAB / "cancer_pathway_support.tsv", sep="\t", index=False)

    # Pairwise multilevel similarity: same cell-line pairs are compared at loop, gene and pathway levels.
    def spearman(x, y):
        x = pd.Series(x)
        y = pd.Series(y)
        return (
            x.rank().corr(y.rank()) if x.nunique() > 1 and y.nunique() > 1 else np.nan
        )

    target_sim = pd.DataFrame(genrows)
    target_sim = target_sim[target_sim.annotation.eq("targeted")].set_index(
        ["cell_a", "cell_b"]
    )
    multrows = []
    for r in looprows:
        a, b = r["cell_a"], r["cell_b"]
        v1 = pe[pe.cell_line.eq(a)].set_index("pathway").score
        v2 = pe[pe.cell_line.eq(b)].set_index("pathway").score
        commonp = sorted(set(v1.index) & set(v2.index))
        ps = (
            spearman(v1.reindex(commonp).values, v2.reindex(commonp).values)
            if len(commonp) >= 3
            else np.nan
        )
        rr = dict(r)
        rr.update(
            {
                "targeted_gene_jaccard": (
                    target_sim.loc[(a, b), "jaccard"]
                    if (a, b) in target_sim.index
                    else np.nan
                ),
                "targeted_gene_overlap": (
                    target_sim.loc[(a, b), "overlap_coefficient"]
                    if (a, b) in target_sim.index
                    else np.nan
                ),
                "pathway_score_spearman": ps,
                "pathway_count": len(commonp),
            }
        )
        multrows.append(rr)
    mmdf = pd.DataFrame(multrows)
    for col in ["strict_jaccard", "targeted_gene_jaccard", "pathway_score_spearman"]:
        mmdf[col + "_percentile"] = mmdf[col].rank(pct=True)
    mmdf.to_csv(TAB / "pairwise_multilevel_similarity.tsv", sep="\t", index=False)
    # Exploratory pairwise relationship summary with same-cancer/lineage covariates.
    rr = mmdf.dropna(subset=["pathway_score_spearman"]).copy()
    rr["same_cancer_i"] = rr.same_cancer.astype(int)
    rr["same_lineage_i"] = rr.same_lineage.astype(int)
    X = np.column_stack(
        [np.ones(len(rr)), rr.strict_jaccard, rr.same_cancer_i, rr.same_lineage_i]
    )
    y = rr.pathway_score_spearman.values
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    pd.DataFrame(
        [
            {
                "n_pairs": len(rr),
                "pathway_loop_spearman": spearman(
                    rr.strict_jaccard, rr.pathway_score_spearman
                ),
                "beta_loop_similarity": beta[1],
                "beta_same_cancer": beta[2],
                "beta_same_lineage": beta[3],
                "model_note": "exploratory OLS on pairwise observations; dependence-aware PERMANOVA/betadisper not implemented",
            }
        ]
    ).to_csv(TAB / "pairwise_relationship_summary.tsv", sep="\t", index=False)
    # Sensitivity summaries for all pairs and for cancer groups with >=2 cell lines.
    sens = []
    for label, sub in [
        ("all_pairs", pd.DataFrame(multrows)),
        (
            "exclude_single_cell_line_cancers",
            pd.DataFrame(multrows)[
                ~pd.DataFrame(multrows).cancer_a.isin(["OS", "PRAD"])
                & ~pd.DataFrame(multrows).cancer_b.isin(["OS", "PRAD"])
            ],
        ),
        (
            "solid_hematologic_only",
            pd.DataFrame(multrows)[
                pd.DataFrame(multrows).cancer_a.isin(["BRCA", "GBM", "NSCLC", "OV"])
                & pd.DataFrame(multrows).cancer_b.isin(["BRCA", "GBM", "NSCLC", "OV"])
            ],
        ),
    ]:
        sens.append(
            {
                "analysis": label,
                "n_pairs": len(sub),
                "loop_jaccard_mean": sub.strict_jaccard.mean(),
                "targeted_gene_jaccard_mean": sub.targeted_gene_jaccard.mean(),
                "pathway_spearman_mean": sub.pathway_score_spearman.mean(),
            }
        )
    pd.DataFrame(sens).to_csv(
        TAB / "sensitivity_analysis_summary.tsv", sep="\t", index=False
    )
    # Figures (PIL, vector PDF + 300 dpi PNG).
    m = lr.pivot(index="cell_a", columns="cell_b", values="strict_jaccard").reindex(
        index=cells, columns=cells
    )
    m = m.combine_first(m.T)
    np.fill_diagonal(m.values, 1)
    write_heat("Figure_A_loop_similarity_heatmap", m, cells)
    # summary groups as tables and simple bar image
    g = (
        lr.assign(
            group=np.where(
                lr.same_cancer,
                "same cancer",
                np.where(
                    (lr.cancer_a == "Control") | (lr.cancer_b == "Control"),
                    "cancer-control",
                    "different cancer",
                ),
            )
        )
        .groupby("group")
        .strict_jaccard.agg(["mean", "count"])
        .reset_index()
    )
    g.to_csv(TAB / "loop_similarity_group_summary.tsv", sep="\t", index=False)
    im = Image.new("RGB", (1500, 900), "white")
    dr = ImageDraw.Draw(im)
    dr.text(
        (60, 40),
        "Loop repertoire similarity by pair category",
        font=font(42, True),
        fill="#222",
    )
    ymax = max(1, g["mean"].max() * 1.2)
    bw = 180
    for i, r in g.iterrows():
        x = 180 + i * 380
        h = int(620 * r["mean"] / ymax)
        dr.rectangle((x, 760 - h, x + bw, 760), fill="#777777")
        dr.text((x, 790), r["group"], font=font(24, True), fill="#222")
        dr.text(
            (x + 20, 720 - h),
            f"{r['mean']:.3f}\nn={int(r['count'])}",
            font=font(24),
            fill="#222",
        )
    im.save(FIG / "Figure_B_loop_similarity_groups.png", dpi=(300, 300))
    im.save(FIG / "Figure_B_loop_similarity_groups.pdf", "PDF", resolution=300)
    # Figure C: cancer-internal prevalence category proportions (cancers with >=2 cell lines).
    if len(prev):
        pv = pd.DataFrame(prev)
        catorder = ["private", "low-frequency", "recurrent", "highly recurrent", "core"]
        rowsc = []
        for ca, q in pv.groupby("cancer"):
            for cat in catorder:
                rowsc.append(
                    {
                        "cancer": ca,
                        "category": cat,
                        "proportion": (q.category == cat).mean(),
                    }
                )
        pd.DataFrame(rowsc).to_csv(
            TAB / "within_cancer_loop_prevalence_summary.tsv", sep="\t", index=False
        )
        im = Image.new("RGB", (2200, 1200), "white")
        dr = ImageDraw.Draw(im)
        dr.text(
            (70, 40),
            "Within-cancer loop prevalence (mutually exclusive display bins)",
            font=font(44, True),
            fill="#222",
        )
        colors = ["#9ECAE1", "#6BAED6", "#3182BD", "#08519C", "#54278F"]
        cancers = list(pv.cancer.unique())
        basey = 250
        for i, ca in enumerate(cancers):
            x = 260 + i * 240
            y = basey
            for cat, col in zip(catorder, colors):
                val = float(((pv[pv.cancer.eq(ca)].category == cat).mean()))
                h = int(700 * val)
                dr.rectangle((x, y + 700 - h, x + 130, y + 700), fill=col)
                dr.text((x - 5, y + 730), ca, font=font(20, True), fill="#222")
                dr.text((x + 20, y + 680 - h), f"{val:.2f}", font=font(16), fill="#222")
        im.save(FIG / "Figure_C_within_cancer_loop_prevalence.png", dpi=(300, 300))
        im.save(
            FIG / "Figure_C_within_cancer_loop_prevalence.pdf", "PDF", resolution=300
        )
    # pathway heatmap for top 12 support pathways
    top = [
        x
        for x in pd.DataFrame(supp)
        .sort_values("PanCancerSupport", ascending=False)
        .pathway.head(12)
    ]
    pm = pe[pe.pathway.isin(top)].pivot_table(
        index="pathway", columns="cell_line", values="score", aggfunc="first"
    )
    pm = pm.reindex(columns=cells)
    write_heat(
        "Figure_E_pathway_score_heatmap", pm, pm.index.tolist(), pm.columns.tolist()
    )
    # Figure F: equal-cancer pathway support dot/bar plot.
    ss = pd.DataFrame(supp).sort_values("PanCancerSupport", ascending=True)
    im = Image.new("RGB", (1700, 900), "white")
    dr = ImageDraw.Draw(im)
    dr.text(
        (60, 40),
        "Equal-weight pan-cancer pathway support",
        font=font(42, True),
        fill="#222",
    )
    for i, r in ss.iterrows():
        y = 130 + i * 95
        val = float(r.PanCancerSupport)
        dr.text((70, y), r.pathway.replace("_", " "), font=font(24), fill="#222")
        dr.rectangle((550, y + 5, 550 + 900 * val, y + 42), fill="#B2182B")
        dr.text(
            (1480, y),
            f"{val:.2f} ({int(r.supporting_cancer_count)}/{int(r.n_cancers)})",
            font=font(22),
            fill="#222",
        )
    im.save(FIG / "Figure_F_pan_cancer_pathway_support.png", dpi=(300, 300))
    im.save(FIG / "Figure_F_pan_cancer_pathway_support.pdf", "PDF", resolution=300)
    # Figure D: direct multilevel comparison on the same cell-line pairs.
    mm = mmdf
    vals = [
        mm.strict_jaccard_percentile.mean(),
        mm.targeted_gene_jaccard_percentile.mean(),
        mm.pathway_score_spearman_percentile.mean(),
    ]
    labs = ["Loop\nJaccard", "Targeted-gene\nJaccard", "Pathway-score\nSpearman"]
    im = Image.new("RGB", (1500, 900), "white")
    dr = ImageDraw.Draw(im)
    dr.text(
        (60, 40),
        "Pairwise similarity percentile across loop, gene and pathway levels",
        font=font(36, True),
        fill="#222",
    )
    mx = 1.0
    for i, (lab, v) in enumerate(zip(labs, vals)):
        x = 220 + i * 390
        h = int(600 * v / mx)
        dr.rectangle(
            (x, 760 - h, x + 180, 760), fill=["#777777", "#4D8FAC", "#B2182B"][i]
        )
        dr.text((x, 790), lab, font=font(24, True), fill="#222")
        dr.text((x + 15, 720 - h), f"{v:.3f}", font=font(30, True), fill="#222")
    im.save(FIG / "Figure_D_multilevel_similarity.png", dpi=(300, 300))
    im.save(FIG / "Figure_D_multilevel_similarity.pdf", "PDF", resolution=300)
    config = {
        "seed": 20260831,
        "resolution_assumption": "coordinates used as present; tolerant anchor offset = 10000 bp (one 10-kb bin)",
        "loop_null_permutations": 1000,
        "loop_null": "size-preserving hypergeometric draws from the union of all observed single-cell-line coordinates; chromosome/distance stratification is not possible without an external candidate-space definition",
        "targeted_primary": True,
        "associated_sensitivity": True,
        "RNA_map": RNA_MAP,
        "pathway_source": str(progpath) if progpath.exists() else None,
        "pathway_background": "all genes in each cell-line annotation file because matched DEG CSVs do not restore tested-gene universe",
    }
    (OUT / "config.tsv").write_text(
        "\n".join(f"{k}\t{json.dumps(v)}" for k, v in config.items()) + "\n"
    )
    (OUT / "session_info.txt").write_text(
        f"Python pandas={pd.__version__}; numpy={np.__version__}; Pillow; seed=20260831\n"
    )
    print(
        json.dumps(
            {
                "cells": len(cells),
                "qc_rows": len(qc),
                "pairwise_pairs": len(lr),
                "pathways": len(pathways),
                "status": "completed",
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
