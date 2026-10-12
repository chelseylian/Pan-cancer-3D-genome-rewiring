#!/usr/bin/env python3
"""ID-preserving hg38->hg19 conversion and anchor/pair QC of current LAML loops."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from collections import defaultdict, Counter
import bisect, gzip, hashlib, json, subprocess
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams.update({"font.family": "Liberation Sans", "pdf.fonttype": 42})
import matplotlib.pyplot as plt

from workflow_paths import (
    RESULT_ROOT as ROOT,
    LIFTOVER_ROOT as OUT,
    SOFTWARE_ROOT,
    REFERENCE_ROOT,
)

INPUT = ROOT / "03_CN_neutral_loops/LAML/res_100kb/CN_neutral_differential_loops.bedpe"
TOOL = SOFTWARE_ROOT / "liftOver"
CHAIN = REFERENCE_ROOT / "hg38ToHg19.over.chain.gz"
COORD = ["chr1", "x1", "x2", "chr2", "y1", "y2"]
CANONICAL = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}
MIN_MATCH = 0.95
LENGTH_MIN = 0.95
LENGTH_MAX = 1.05
SPAN_MIN = 0.9
SPAN_MAX = 1.1
GAP_MAX = 100


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def run_liftover(bed, mode):
    mapped = OUT / f"anchors_hg19_{mode}.bed"
    failed = OUT / f"anchors_unmapped_{mode}.bed"
    command = [str(TOOL), f"-minMatch={MIN_MATCH}"]
    if mode == "multiple":
        command += [
            "-multiple",
            "-noSerial",
            "-minSizeQ=1",
            "-minChainT=0",
            "-minChainQ=0",
        ]
    command += [str(bed), str(CHAIN), str(mapped), str(failed)]
    result = subprocess.run(command, capture_output=True, text=True)
    (OUT / f"liftOver_{mode}.log").write_text(
        " ".join(command) + "\n" + result.stdout + result.stderr
    )
    result.check_returncode()
    hits = defaultdict(list)
    reasons = {}
    reason = ""
    for line in mapped.read_text().splitlines():
        x = line.split("\t")
        hits[x[3]].append((x[0], int(x[1]), int(x[2]), x[5]))
    for line in failed.read_text().splitlines():
        if line.startswith("#"):
            reason = line.lstrip("#").strip()
        elif line.strip():
            reasons[line.split("\t")[3]] = reason
    return hits, reasons, command


def chain_intersections(keys, ids):
    # t=hg38 source; q=hg19 target. Check actual chain blocks, including internal gaps.
    bychrom = defaultdict(list)
    for key in keys:
        bychrom[key[0]].append(key)
    starts = {c: [k[1] for k in v] for c, v in bychrom.items()}
    maxlen = {c: max(k[2] - k[1] for k in v) for c, v in bychrom.items()}
    hits = defaultdict(lambda: defaultdict(list))
    metadata = {}
    with gzip.open(CHAIN, "rt") as f:
        for line in f:
            x = line.split()
            if not x:
                continue
            if x[0] == "chain":
                (
                    _,
                    score,
                    tname,
                    tsize,
                    tstrand,
                    tstart,
                    tend,
                    qname,
                    qsize,
                    qstrand,
                    qstart,
                    qend,
                    cid,
                ) = x
                assert tstrand == "+"
                ts = int(tstart)
                qs = int(qstart)
                qsize = int(qsize)
                metadata[cid] = {
                    "chain_id": cid,
                    "chain_score": int(score),
                    "target_chrom": qname,
                    "target_strand": qstrand,
                }
            else:
                size = int(x[0])
                te = ts + size
                if tname in bychrom:
                    ks = bychrom[tname]
                    ss = starts[tname]
                    lo = bisect.bisect_right(ss, ts - maxlen[tname])
                    hi = bisect.bisect_left(ss, te)
                    for key in ks[lo:hi]:
                        left = max(ts, key[1])
                        right = min(te, key[2])
                        if right <= left:
                            continue
                        qleft = qs + left - ts
                        qright = qs + right - ts
                        if qstrand == "-":
                            qleft, qright = qsize - qright, qsize - qleft
                        hits[ids[key]][cid].append((left, right, qleft, qright))
                if len(x) == 3:
                    ts = te + int(x[1])
                    qs += size + int(x[2])
                else:
                    ts = te
                    qs += size
    return hits, metadata


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(exist_ok=True)
    source = pd.read_csv(INPUT, sep="\t")
    assert not source.duplicated(COORD).any()
    assert source.chr1.eq(source.chr2).all()
    source["loop_id"] = [f"LAML_loop_{i:06d}" for i in range(1, len(source) + 1)]
    keys = sorted(
        {(str(r.chr1), int(r.x1), int(r.x2)) for r in source.itertuples()}
        | {(str(r.chr2), int(r.y1), int(r.y2)) for r in source.itertuples()}
    )
    assert all(e > s >= 0 for c, s, e in keys)
    ids = {k: f"anchor_{i:06d}" for i, k in enumerate(keys, 1)}
    source["anchor1_id"] = [ids[(r.chr1, r.x1, r.x2)] for r in source.itertuples()]
    source["anchor2_id"] = [ids[(r.chr2, r.y1, r.y2)] for r in source.itertuples()]
    source.to_csv(OUT / "LAML_CN_neutral_loops_hg38_with_ID.tsv", sep="\t", index=False)
    bed = OUT / "anchors_hg38.bed"
    bed.write_text(
        "".join(f"{c}\t{s}\t{e}\t{ids[(c,s,e)]}\t0\t+\n" for c, s, e in keys)
    )
    # Also preserve loop/side IDs explicitly in a table, rather than pairing by row order.
    memberships = [
        {
            "loop_id": r.loop_id,
            "side": side,
            "anchor_id": getattr(r, f"anchor{side}_id"),
        }
        for r in source.itertuples()
        for side in [1, 2]
    ]
    pd.DataFrame(memberships).to_csv(
        OUT / "loop_anchor_ID_membership.tsv", sep="\t", index=False
    )
    multi, reasons, command = run_liftover(bed, "multiple")
    strict, strict_reasons, strict_command = run_liftover(bed, "single")
    blocks, chain_meta = chain_intersections(keys, ids)
    anchor_rows = []
    candidate_rows = []
    segment_rows = []
    lookup = {}
    for chrom, start, end in keys:
        aid = ids[(chrom, start, end)]
        length = end - start
        qualified = []
        partial_n = 0
        for cid, segs in blocks[aid].items():
            segs.sort()
            m = chain_meta[cid]
            covered = sum(b - a for a, b, _, _ in segs)
            coverage = covered / length
            if coverage < 0.01:
                continue
            sgaps = [max(0, segs[i][0] - segs[i - 1][1]) for i in range(1, len(segs))]
            tgaps = [
                max(
                    0,
                    (
                        (segs[i][2] - segs[i - 1][3])
                        if m["target_strand"] == "+"
                        else (segs[i - 1][2] - segs[i][3])
                    ),
                )
                for i in range(1, len(segs))
            ]
            runs = 1 + sum(a > GAP_MAX or b > GAP_MAX for a, b in zip(sgaps, tgaps))
            left = min(s[2] for s in segs)
            right = max(s[3] for s in segs)
            candidate = {
                "anchor_id": aid,
                **m,
                "source_coverage": coverage,
                "aligned_bp": covered,
                "alignment_block_n": len(segs),
                "large_gap_segment_n": runs,
                "max_source_gap_bp": max(sgaps, default=0),
                "max_target_gap_bp": max(tgaps, default=0),
                "source_start_mapped": segs[0][0] == start,
                "source_end_mapped": segs[-1][1] == end,
                "target_start": left,
                "target_end": right,
                "length_ratio": (right - left) / length,
                "qualifies_min_match": coverage >= MIN_MATCH,
            }
            candidate_rows.append(candidate)
            for i, (a, b, c, d) in enumerate(segs, 1):
                segment_rows.append(
                    {
                        "anchor_id": aid,
                        "chain_id": cid,
                        "block_number": i,
                        "hg38_chrom": chrom,
                        "hg38_start": a,
                        "hg38_end": b,
                        "hg19_chrom": m["target_chrom"],
                        "hg19_start": c,
                        "hg19_end": d,
                        "strand": m["target_strand"],
                    }
                )
            if coverage >= MIN_MATCH:
                qualified.append(candidate)
            else:
                partial_n += 1
        flags = []
        raw = multi[aid]
        primary = qualified[0] if len(qualified) == 1 else None
        if len(raw) > 1 or len(qualified) > 1:
            flags.append("multiple_mappings")
        elif len(raw) == 0:
            flags.append("unmapped_or_insufficient_coverage")
        elif primary is None:
            flags.append("chain_audit_no_unique_95pct_mapping")
        if primary is not None:
            p = primary
            if len(raw) == 1 and raw[0] != (
                p["target_chrom"],
                p["target_start"],
                p["target_end"],
                p["target_strand"],
            ):
                flags.append("ucsc_chain_coordinate_disagreement")
            if len(strict[aid]) != 1:
                flags.append("strict_single_mapping_failed")
            if p["target_chrom"] not in CANONICAL:
                flags.append("noncanonical_target")
            if p["large_gap_segment_n"] > 1:
                flags.append("fragmented_anchor_large_internal_gap")
            if not p["source_start_mapped"] or not p["source_end_mapped"]:
                flags.append("anchor_boundary_trimmed")
            if not LENGTH_MIN <= p["length_ratio"] <= LENGTH_MAX:
                flags.append("anchor_length_change")
        status = "pass" if not flags else flags[0]
        record = {
            "anchor_id": aid,
            "hg38_chrom": chrom,
            "hg38_start": start,
            "hg38_end": end,
            "original_length": length,
            "ucsc_output_n": len(raw),
            "qualified_chain_n": len(qualified),
            "partial_chain_n": partial_n,
            "ucsc_unmapped_reason": reasons.get(aid, ""),
            "strict_unmapped_reason": strict_reasons.get(aid, ""),
            "status": status,
            "all_failure_flags": ";".join(flags),
        }
        if primary:
            record.update({k: v for k, v in primary.items() if k != "anchor_id"})
        anchor_rows.append(record)
        lookup[aid] = (primary, status, flags)
    anchors = pd.DataFrame(anchor_rows)
    anchors.to_csv(OUT / "anchor_QC.tsv", sep="\t", index=False)
    pd.DataFrame(candidate_rows).to_csv(
        OUT / "anchor_chain_candidates.tsv.gz",
        sep="\t",
        index=False,
        compression="gzip",
    )
    pd.DataFrame(segment_rows).to_csv(
        OUT / "anchor_chain_aligned_segments.tsv.gz",
        sep="\t",
        index=False,
        compression="gzip",
    )
    loops = []
    kept = []
    for r in source.itertuples():
        p1, s1, f1 = lookup[r.anchor1_id]
        p2, s2, f2 = lookup[r.anchor2_id]
        oldspan = abs((r.x1 + r.x2 - r.y1 - r.y2) / 2)
        oldoverlap = max(0, min(r.x2, r.y2) - max(r.x1, r.y1))
        failures = []
        review = []
        notes = []
        if oldspan == 0:
            failures.append("original_collapsed_loop")
        if s1 != "pass" or s2 != "pass":
            failures.append("anchor_QC_failure")
        record = {
            "loop_id": r.loop_id,
            "anchor1_id": r.anchor1_id,
            "anchor2_id": r.anchor2_id,
            **{f"hg38_{c}": getattr(r, c) for c in COORD},
            "anchor1_status": s1,
            "anchor2_status": s2,
            "anchor1_flags": ";".join(f1),
            "anchor2_flags": ";".join(f2),
            "source_cis": r.chr1 == r.chr2,
            "source_midpoint_span": oldspan,
            "source_overlap_bp": oldoverlap,
        }
        if p1 is not None and p2 is not None:
            c1, a, b = p1["target_chrom"], p1["target_start"], p1["target_end"]
            c2, c, d = p2["target_chrom"], p2["target_start"], p2["target_end"]
            cis = c1 == c2
            span = abs((a + b - c - d) / 2) if cis else np.nan
            ratio = span / oldspan if oldspan > 0 and cis else np.nan
            overlap = max(0, min(b, d) - max(a, c)) if cis else 0
            reversed_order = bool(
                cis
                and oldspan > 0
                and np.sign((r.x1 + r.x2) - (r.y1 + r.y2)) != np.sign((a + b) - (c + d))
            )
            record.update(
                {
                    "hg19_chr1": c1,
                    "hg19_x1": a,
                    "hg19_x2": b,
                    "hg19_chr2": c2,
                    "hg19_y1": c,
                    "hg19_y2": d,
                    "target_strand1": p1["target_strand"],
                    "target_strand2": p2["target_strand"],
                    "chain_id1": p1["chain_id"],
                    "chain_id2": p2["chain_id"],
                    "target_cis": cis,
                    "target_midpoint_span": span,
                    "span_ratio": ratio,
                    "target_overlap_bp": overlap,
                    "order_reversed": reversed_order,
                }
            )
            if not cis:
                failures.append("cis_to_trans")
            elif span == 0 and oldspan > 0:
                failures.append("newly_collapsed_loop")
            if oldoverlap == 0 and overlap > 0:
                failures.append("new_anchor_overlap")
            if cis and oldspan > 0 and not SPAN_MIN <= ratio <= SPAN_MAX:
                failures.append("loop_span_change")
            if c1 != r.chr1 or c2 != r.chr2:
                review.append("chromosome_identity_change")
            if reversed_order:
                if (
                    p1["chain_id"] == p2["chain_id"]
                    and p1["target_strand"] == p2["target_strand"] == "-"
                ):
                    notes.append("order_reversal_supported_by_same_negative_chain")
                else:
                    review.append("order_reversal_requires_manual_review")
            elif p1["target_strand"] != p2["target_strand"]:
                review.append("discordant_anchor_orientation")
        status = "rejected" if failures else "manual_review" if review else "valid"
        record.update(
            {
                "status": status,
                "primary_reason": (
                    failures[0] if failures else review[0] if review else "valid"
                ),
                "failure_flags": ";".join(failures),
                "review_flags": ";".join(review),
                "notes": ";".join(notes),
            }
        )
        loops.append(record)
        if status == "valid":
            row = {col: getattr(r, col) for col in source.columns}
            row.update({"chr1": c1, "x1": a, "x2": b, "chr2": c2, "y1": c, "y2": d})
            # Fields tied to original genome geometry are retained with explicit hg38_ prefix.
            for col in ["strand1", "strand2", "centroid1", "centroid2", "radius"]:
                if col in row:
                    row["hg38_" + col] = row.pop(col)
            row["strand1"] = p1["target_strand"]
            row["strand2"] = p2["target_strand"]
            row["centroid1"] = (a + b) / 2
            row["centroid2"] = (c + d) / 2
            row["hg19_anchor_order_reversed"] = reversed_order
            row["hg19_span_ratio"] = ratio
            kept.append(row)
    qc = pd.DataFrame(loops)
    qc.to_csv(OUT / "loop_QC_all.tsv", sep="\t", index=False)
    qc.loc[qc.status.eq("rejected")].to_csv(
        OUT / "rejected_loops.tsv", sep="\t", index=False
    )
    qc.loc[qc.status.eq("manual_review")].to_csv(
        OUT / "manual_review_loops.tsv", sep="\t", index=False
    )
    qc.loc[qc.order_reversed.eq(True)].to_csv(
        OUT / "order_reversal_cases.tsv", sep="\t", index=False
    )
    anchors.groupby("status").size().rename("anchor_n").reset_index().to_csv(
        OUT / "anchor_QC_summary.tsv", sep="\t", index=False
    )
    valid = pd.DataFrame(kept)
    valid.to_csv(
        OUT / "LAML_CN_neutral_differential_loops_hg19_valid.bedpe",
        sep="\t",
        index=False,
    )
    assert len(qc) == len(source) and not qc.loop_id.duplicated().any()
    assert len(valid) == qc.status.eq("valid").sum()
    assert valid.chr1.eq(valid.chr2).all()
    counts = (
        qc.groupby(["status", "primary_reason"]).size().rename("loop_n").reset_index()
    )
    counts["percent_all_input"] = 100 * counts.loop_n / len(source)
    counts.to_csv(OUT / "loop_retention_summary.tsv", sep="\t", index=False)
    flags = Counter(
        flag
        for v in qc.failure_flags.tolist() + qc.review_flags.tolist()
        for flag in v.split(";")
        if flag
    )
    pd.DataFrame(
        [
            {"flag": k, "loop_n": v, "note": "nonexclusive counts"}
            for k, v in flags.items()
        ]
    ).to_csv(OUT / "loop_nonexclusive_flags.tsv", sep="\t", index=False)
    collapsed = int((qc.source_midpoint_span == 0).sum())
    n = len(source)
    v = len(valid)
    m = int(qc.status.eq("manual_review").sum())
    params = {
        "input": str(INPUT),
        "output_directory": str(OUT),
        "input_loop_n": n,
        "unique_anchor_n": len(keys),
        "valid_loop_n": v,
        "manual_review_loop_n": m,
        "rejected_loop_n": n - v - m,
        "valid_loop_retention_rate": v / n,
        "original_collapsed_loop_n": collapsed,
        "retention_rate_excluding_original_collapsed": v / (n - collapsed),
        "chain_download_url": "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz",
        "minMatch": MIN_MATCH,
        "anchor_length_ratio_range": [LENGTH_MIN, LENGTH_MAX],
        "cis_midpoint_span_ratio_range": [SPAN_MIN, SPAN_MAX],
        "max_allowed_internal_gap_bp": GAP_MAX,
        "boundaries": "both source anchor endpoints must be covered by alignment blocks",
        "unique_mapping": "one UCSC multiple-mode output and one chain covering at least minMatch; strict single-mode also required",
        "small_indels": "alignment blocks separated by <=100bp permitted; any larger source or target internal gap is fragmentation and rejected, never glued across large gaps",
        "order_reversal": "same negative-strand chain supports reversal; otherwise manual_review, not counted valid until resolved",
        "pairing": "stable loop_id and explicit anchor-side IDs; target anchor order not silently swapped",
        "coordinates": "BED 0-based half-open; original 10kb anchors without expansion",
        "statistics": "original observed/expected/FDR fields carried as source loop evidence; not recalculated on hg19",
        "commands": [command, strict_command],
        "sha256": {str(p): sha(p) for p in [INPUT, CHAIN, TOOL, Path(__file__)]},
    }
    (OUT / "analysis_parameters.json").write_text(json.dumps(params, indent=2) + "\n")
    fig, ax = plt.subplots(figsize=(6.3, 4.8))
    bottom = 0
    for status, color in [
        ("valid", "#4C78A8"),
        ("manual_review", "#ECA82C"),
        ("rejected", "#B8B8B8"),
    ]:
        num = int(qc.status.eq(status).sum())
        percent = 100 * num / n
        ax.bar(
            [0],
            [percent],
            bottom=bottom,
            color=color,
            width=0.5,
            label=f"{status}: {num:,} ({percent:.2f}%)",
        )
        if percent >= 4:
            ax.text(
                0,
                bottom + percent / 2,
                f"{num:,}\n{percent:.2f}%",
                ha="center",
                va="center",
                fontsize=11,
            )
        bottom += percent
    ax.set_xticks([0], [f"LAML hg38 → hg19\n(n={n:,} CN-neutral Diff loops)"])
    ax.set_ylim(0, 100)
    ax.set_ylabel("Percentage of input loops (%)")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(1.02, 1))
    fig.tight_layout()
    fig.savefig(OUT / "LAML_liftover_valid_loop_retention.pdf", bbox_inches="tight")
    fig.savefig(
        OUT / "LAML_liftover_valid_loop_retention.png", dpi=400, bbox_inches="tight"
    )
    plt.close(fig)
    text = f"""# LAML CN-neutral Diff loop：hg38 → hg19 liftOver\n\n输入：{INPUT}\n\n全部输入 **{n:,}** 条；有效 **{v:,}** 条；待复核 **{m:,}** 条；剔除 **{n-v-m:,}** 条。\n\n**有效loop保留率：{v:,}/{n:,} = {100*v/n:.4f}%**。原始两anchor相同、跨度为0的loop共{collapsed:,}条，均单独标记为 original_collapsed_loop；排除它们后的补充保留率为 {100*v/(n-collapsed):.4f}%。待复核不计入有效数。\n\n## 转换与质控规则\n\n使用UCSC官方hg38ToHg19.over.chain.gz、现有UCSC liftOver，BED为0-based half-open。两个anchor独立转换，保留loop_id、side、anchor_id；按ID合并，不依赖输出行顺序。相同anchor可复用一次转换，loop/side关系保存在loop_anchor_ID_membership.tsv。\n\n1. minMatch=0.95；运行允许multiple的检测及不允许multiple的严格模式。唯一映射必须两种模式一致，且chain块审计恰有一个>=95%覆盖的候选；无映射或多重映射的anchor所属loop剔除。低覆盖的其他chain候选也保存在审计表，但不定义为合格的完整映射。\n2. anchor两端必须有对齐块覆盖，长度比在0.95–1.05。逐chain检查对齐块，任何源或目标内部缺口>100bp（10kb anchor的1%）视为明显拆分，剔除，不将拆分片段外侧边界拼成大区间。<=100bp的小indel允许，逐块坐标和最大缺口完整保存。\n3. 原始cis转换后仍需cis；剔除新增anchor重叠、新增跨度0塌缩及跨度比不在0.9–1.1的loop。原始跨度0另行剔除，绝不将它归因于liftOver。染色体身份改变或两侧方向不一致列待复核。\n4. 左右翻转不自动判错：两侧同一个负向chain支持的翻转可保留并标记；其他翻转列待复核。输出anchor1/2仍对应原ID顺序。\n\n主结果：LAML_CN_neutral_differential_loops_hg19_valid.bedpe。坐标已转hg19，原观察值与FDR是hg38来源loop的证据而非重新检验。原centroid/strand/radius加hg38_前缀保存；hg19 centroid以新anchor中点表示。\n\norder_reversal_cases.tsv保存全部左右顺序翻转的loop及负向chain核查结果。anchor_QC_summary.tsv汇总anchor状态。loop_QC_all.tsv是全部逐loop审计；rejected_loops.tsv和manual_review_loops.tsv分别保留剔除/待复核条目。loop_retention_summary.tsv主原因互斥；loop_nonexclusive_flags.tsv可以同一loop有多项原因，不可累加当总数。anchor_QC.tsv、anchor_chain_candidates.tsv.gz、anchor_chain_aligned_segments.tsv.gz保存完整唯一性、覆盖和拆分证据。\n\n代码：{Path(__file__)}\n\n复现：`python {Path(__file__)}`\n\nUCSC方法文档：https://www.genome.ucsc.edu/goldenPath/help/hgTracksHelp.html\n"""
    (OUT / "README.md").write_text(text)
    print(
        json.dumps(
            {
                k: params[k]
                for k in [
                    "input_loop_n",
                    "unique_anchor_n",
                    "valid_loop_n",
                    "manual_review_loop_n",
                    "rejected_loop_n",
                    "valid_loop_retention_rate",
                    "retention_rate_excluding_original_collapsed",
                ]
            },
            indent=2,
        ),
        flush=True,
    )
    print(counts.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
