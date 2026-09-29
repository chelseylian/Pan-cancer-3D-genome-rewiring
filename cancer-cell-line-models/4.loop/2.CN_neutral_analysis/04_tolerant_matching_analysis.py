#!/usr/bin/env python3
"""Non-destructive ±1-bin loop matching sensitivity analysis; no randomization."""

import importlib.util
import itertools
from pathlib import Path

import numpy as np
import pandas as pd

CODE_DIR = Path(__file__).resolve().parent
HERE = Path("output/4.loop/HiNT_CNV/04_reanalysis")
TABLE, FIG = HERE / "08.tables", HERE / "07.figures"
BIN = 10_000
spec = importlib.util.spec_from_file_location(
    "base", CODE_DIR.parent / "1.CNV_correction/06_run_cn_neutral_reanalysis.py"
)
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)

mapping = pd.read_csv(HERE / "00.audit/cell_line_name_mapping.tsv", sep="\t")
mapping = mapping[mapping.status.eq("matched")].copy()
cells = mapping.cell_raw.tolist()
assert len(cells) == 45, f"Expected 45 matched cell lines, found {len(cells)}"
loops = {}
for _, r in mapping.iterrows():
    parsed, _, _ = base.parse_loops(r.matched_loop_dir)
    loops[r.cell_raw] = {x["id"] for x in parsed}


def tolerant_shared(a, b, step=BIN):
    # A loop matches if both corresponding anchors are within ±1 10-kb bin.
    # Matching is one-to-one and uses nearest total bin displacement.
    idx = {}
    for j, x in enumerate(b):
        idx.setdefault((x[0], x[3], x[1] // step, x[4] // step), []).append((j, x))
    used, n = set(), 0
    for x in a:
        cand = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for j, y in idx.get(
                    (x[0], x[3], x[1] // step + dx, x[4] // step + dy), []
                ):
                    if j in used:
                        continue
                    if all(abs(y[k] - x[k]) <= step for k in (1, 2, 4, 5)):
                        cand.append(
                            (abs((y[1] - x[1]) // step) + abs((y[4] - x[4]) // step), j)
                        )
        if cand:
            _, j = min(cand)
            used.add(j)
            n += 1
    return n


def jac(s, na, nb):
    return s / (na + nb - s) if na + nb - s else np.nan


def lineage(c):
    if c == "Control":
        return "Control"
    if c in {"BRCA", "GBM", "NSCLC", "OS", "OV", "PRAD"}:
        return "Solid tumor"
    if c in {"LAML", "MCL", "T-ALL"}:
        return "Hematologic tumor"
    return "Other"


def groups(ca, cb):
    la, lb = lineage(ca), lineage(cb)
    out = []
    if ca == cb and ca != "Control":
        out += ["Same cancer type"]
    if ca != cb and "Control" not in (ca, cb):
        out += ["Different cancer types"]
    if "Control" in (la, lb) and ca != cb:
        out += ["Cancer-control"]
    if la == lb == "Solid tumor":
        out += ["Solid-solid"]
    if la == lb == "Hematologic tumor":
        out += ["Hematologic-hematologic"]
    if {la, lb} == {"Solid tumor", "Hematologic tumor"}:
        out += ["Solid-hematologic"]
    return out


rows, long = [], []
for a, b in itertools.combinations(cells, 2):
    ca = mapping.loc[mapping.cell_raw.eq(a), "cancer"].iloc[0]
    cb = mapping.loc[mapping.cell_raw.eq(b), "cancer"].iloc[0]
    A, B = loops[a], loops[b]
    strict = len(A & B)
    tolerant = tolerant_shared(list(A), list(B))
    row = {
        "cell_a": a,
        "cell_b": b,
        "cancer_a": ca,
        "cancer_b": cb,
        "lineage_a": lineage(ca),
        "lineage_b": lineage(cb),
        "n_a": len(A),
        "n_b": len(B),
        "strict_shared": strict,
        "strict_jaccard": jac(strict, len(A), len(B)),
        "tolerant_shared": tolerant,
        "tolerant_jaccard": jac(tolerant, len(A), len(B)),
    }
    row["comparison_groups"] = ";".join(groups(ca, cb))
    rows.append(row)
    for g in groups(ca, cb):
        long.append(
            {
                **{k: row[k] for k in ["cell_a", "cell_b", "cancer_a", "cancer_b"]},
                "comparison": g,
                "tolerant_jaccard": row["tolerant_jaccard"],
                "strict_jaccard": row["strict_jaccard"],
            }
        )
pairs = pd.DataFrame(rows)
group_df = pd.DataFrame(long)
pairs.to_csv(
    TABLE / "pairwise_loop_similarity_tolerant_recomputed.tsv", sep="\t", index=False
)
group_df.to_csv(
    TABLE / "pairwise_loop_similarity_comparison_groups.tsv", sep="\t", index=False
)

class_order = {"Control": 0, "Solid tumor": 1, "Hematologic tumor": 2}
orddf = mapping.assign(
    _lin=mapping.cancer.map(lineage),
    _ord=mapping.cancer.map(lambda x: class_order.get(lineage(x), 9)),
)
orddf = orddf.sort_values(["_ord", "cancer", "cell_raw"], kind="stable")
ordered = orddf.cell_raw.tolist()
cancers = orddf.cancer.tolist()
S = pd.DataFrame(np.nan, index=ordered, columns=ordered)
T = S.copy()
for _, r in pairs.iterrows():
    S.loc[r.cell_a, r.cell_b] = S.loc[r.cell_b, r.cell_a] = r.strict_jaccard
    T.loc[r.cell_a, r.cell_b] = T.loc[r.cell_b, r.cell_a] = r.tolerant_jaccard
S.to_csv(TABLE / "loop_jaccard_strict_matrix.tsv", sep="\t", index_label="cell_line")
T.to_csv(TABLE / "loop_jaccard_tolerant_matrix.tsv", sep="\t", index_label="cell_line")

summary = (
    group_df.groupby("comparison", sort=False)
    .agg(
        n_pairs=("tolerant_jaccard", "size"),
        tolerant_jaccard_mean=("tolerant_jaccard", "mean"),
        tolerant_jaccard_median=("tolerant_jaccard", "median"),
        strict_jaccard_mean=("strict_jaccard", "mean"),
        strict_jaccard_median=("strict_jaccard", "median"),
    )
    .reset_index()
)
summary.to_csv(
    TABLE / "pairwise_loop_similarity_tolerant_group_summary.tsv", sep="\t", index=False
)
audit = pd.DataFrame(
    [
        {
            "matched_cell_lines": len(cells),
            "pairwise_pairs": len(pairs),
            "tolerance_bp_per_anchor": BIN,
            "tolerance_definition": "each anchor start/end within ±10,000 bp; one-to-one nearest match",
            "strict_definition": "complete canonical chr/start/end tuple equality",
            "randomization_run": False,
            "strict_mean_jaccard": pairs.strict_jaccard.mean(),
            "tolerant_mean_jaccard": pairs.tolerant_jaccard.mean(),
            "strict_median_jaccard": pairs.strict_jaccard.median(),
            "tolerant_median_jaccard": pairs.tolerant_jaccard.median(),
        }
    ]
)
audit.to_csv(HERE / "00.audit/tolerant_matching_audit.tsv", sep="\t", index=False)
print(audit.to_string(index=False))
