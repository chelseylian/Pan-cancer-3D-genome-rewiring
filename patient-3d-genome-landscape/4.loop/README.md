# 三癌种 loop 分析

本目录整理当前七项结果。`workflow_paths.py` 集中管理路径；数据、参考文件和软件分别放在项目根目录的 `data/`、`reference/`、`software/`，结果统一写入 `results/patient-3d-genome-landscape/4.loop/HiNT_CNV/`。Python脚本按自身位置定位项目，不依赖启动目录。

## 输入与运行顺序

相对路径均以 `patient-3d-genome-landscape/` 为起点。完整文件清单见 `resources/input_layout.tsv`。大型数据和参考文件不随代码复制；将现有数据放置或链接到相应位置即可。

1. `00_call_loop.sh` 是单样本HiCCUPS调用工具，读取 `data/patient-3d-genome-landscape/hic/{control,cancer}/`，结果写入 `results/patient-3d-genome-landscape/4.loop/called_loops/`。
2. `01_diffloop_hicdcplus.R` 保留原HiCDCPlus差异检验流程，默认配置为NSCLC的原样本列表，结果写入 `results/patient-3d-genome-landscape/4.loop/diffloop/`。它不是三个癌种合并、共识筛选的完整自动流程。当前七项结果使用已完成合并与筛选的癌种级BEDPE，而非直接使用该R脚本的染色体级结果。
3. CNV分析读取full-depth allValidPairs和准备好的癌种级BEDPE。`1.CNV_correction/00` → `01` → `02` → `03` → `04` 依次执行输入审计、coverage、参考协变量、HiNT CNV和loop过滤。`04` 输出是所有下游分析的共同入口，不再依赖旧GO或DEG结果。
4. `run_analysis.py` 按依赖顺序运行下表的八个脚本，生成七项结果以及配套的Jaccard图。cell cycle先计算统计表，再绘制最终分组热图。

CNV默认同时处理50 kb和100 kb；当前结果均读取100 kb筛选结果。±0.3阈值、至少两个肿瘤同方向支持、正常样本严格多数同方向伪影过滤规则保持不变。任一anchor触及癌种级CNV mask的loop剔除。100 kb是CNV筛选尺度，不是loop anchor宽度。

准备好的差异loop文件位于 `data/pan_cancer_hic_analysis/3_type_patient/0.analysis/3.loop/3.loop_annotation_gene/`：

- `BRCA_diff_23chr_merged.consensus_ge3.sig.bedpe`
- `LAML_diff_23chr_merged.consensus_ge3.sig.bedpe`
- `NSCLC_diff_23chr_merged.consensus_ge3.sig.filtered.bedpe`

这些上游输入需保留 `#chr1` 表头及原坐标列。CNV过滤后的BEDPE有普通表头 `chr1,x1,x2,chr2,y1,y2`，直接传递给下游。不要将未过滤BEDPE替换到CN-neutral结果目录。

```bash
# 在项目根目录执行；使用含相应依赖的Python/R环境。
make -C 4.loop/1.CNV_correction/bin
python 4.loop/1.CNV_correction/00_build_manifest.py
python 4.loop/1.CNV_correction/01_run_allvalidpairs_to_coverage.py
python 4.loop/1.CNV_correction/02_build_hint_covariates.py
python 4.loop/1.CNV_correction/03_run_hint_cnv.py
python 4.loop/1.CNV_correction/04_standardize_and_filter_loops.py --resolution 100000
python 4.loop/run_analysis.py
```

如果已有相同规则的CNV结果，可复用 `00_input_audit/`、`01_raw_coverage/`、`01_references/`、`02_HiNT_CNV/`、`03_CN_neutral_loops/`，然后从所需阶段开始。下游至少需要三个癌种 `03_CN_neutral_loops/{cancer}/res_100kb/` 下的 `CN_neutral_differential_loops.bedpe` 和 `cancer_level_HiNT_CNV_mask.bed`。缺少mask会报错，避免意外绘制未去除CNV的结果。

## 当前结果与依赖

下表输出目录均位于统一的HiNT_CNV结果根目录。

| 脚本（`2.CN_neutral_analysis/`） | 主要输入 | 输出目录与主图 |
|---|---|---|
| `01_loop_length.py` | 原癌种级Tumor/Normal loops + CNV mask | `04_loop_length/loop_length_lineplot_with_errorbar_HiNT_CN_neutral.pdf` |
| `02_loop_intensity.py` | 同上，使用原observed强度列 | `05_loop_intensity/loop_intensity_lineplot_with_errorbar_HiNT_CN_neutral.pdf` |
| `03_laml_liftover.py` | LAML CN-neutral Diff loops + chain | `06_LAML_hg38_to_hg19_liftover/LAML_liftover_valid_loop_retention.pdf` |
| `04_anchor_CDS_regions.py` | 三癌种CN-neutral Diff loops + CDS | `07_anchor_CDS_regions/anchor_region_CDS_coding_noncoding_100pct_stacked_bar.pdf` |
| `05_direct_loop_biotypes.py` | 三癌种CN-neutral Diff loops + TSS/biotype | `08_direct_loop_biotypes/direct_loop_biotype_100pct_stacked_bar.pdf` |
| `06_loop_similarity_hg19.py` | BRCA/NSCLC原生hg19 loops + `03`的LAML有效hg19 loops | `09_loop_similarity_hg19_10kb/Diff_loop_position_overlap_UpSet_10kb.pdf`，以及Jaccard三角热图 |
| `07_cell_cycle_correlations.py` | `05`的基因注释与来源校验 + TCGA表达矩阵 + 固定参考基因表 | `08_direct_loop_biotypes/cell_cycle_protein_coding_non_protein_coding_correlations.tsv`等中间表 |
| `08_plot_cell_cycle_grouped_heatmap.py` | `07`的相关性统计表 | `08_direct_loop_biotypes/cell_cycle_mixed_biotypes_grouped_heatmap.pdf` |

所有主图同时保存PNG，统计表、参数、输入校验和绘图中间文件保留在对应结果目录。可用 `python 4.loop/run_analysis.py --start 5 --stop 8` 从基因注释阶段重算；`--dry-run` 仅列出命令。CDS、biotype和相似性脚本支持 `--plot-only`；热图直接运行 `08` 即可重画。

## 方法中需要区分的定义

- **长度与强度**：分别对原Tumor/Normal的合并loop施加相同癌种级CNV mask，随后计算原尺度均值和SEM，以log2(mean+1)展示；Mann–Whitney双侧检验并对三个癌种做BH校正。保留原bootstrap设置。它们的输入不是Diff-loop基因集合。
- **liftover**：稳定loop/anchor ID配对；两个anchor均成功、唯一，边界覆盖完整；anchor长度比0.95–1.05，内部大于100 bp的断裂剔除。cis关系保持，跨度比0.9–1.1，异常重叠/塌缩剔除；有负向chain支持的顺序翻转保留，其他翻转待复核。有效loop数除以全部输入loop数为主保留率。
- **编码区域**：每癌种合并两侧anchor并按完全相同坐标去重，不外扩、不合并不相同的重叠anchor。与protein-coding CDS至少重叠1 bp归编码区域，其余为非CDS区域，包括UTR、内含子、非编码基因区和基因间区。分母是有效去重anchor数量，不是基因数或覆盖碱基数。用bedtools coverage独立核验。
- **基因类型**：TSS在原anchor内，不外扩。沿用已有注释坐标约定 `anchor_start <= TSS <= anchor_end`；按癌种去重gene symbol，已知biotype分为protein_coding与其余类型，未知类型另行审计并不计入比例分母。BRCA/NSCLC用hg19 gtf_new.bed定位TSS、GENCODE v19定类型；LAML用GRCh38.104。
- **位置相似性**：全流程hg19。两anchor可交换，染色体对相同且四个边界偏移均≤10 kb。按距离优先做确定性complete-link分组，每癌种每组最多一个loop。UpSet统计互斥的位置组数，Jaccard基于同一组ID集合；不按anchor数计数，也不做传递性连通分量合并。
- **cell cycle**：使用随代码保留的1,823个参考基因。TCGA tumor每患者一份样本，NSCLC对应LUAD表达队列；参考基因在癌种内z-score后取样本均值得分，候选基因与得分做Spearman相关，BH按癌种全部候选一起校正。缺失P以1参与BH，rho保留缺失。候选与参考集重叠基因不从score中删除，与已有结果一致。
- **热图**：列顺序NSCLC、BRCA、LAML；行块依次三癌种共有、两癌种共有、单癌种特有，块内Ward聚类；仅聚类距离计算将缺失填0。删除三列rho均缺失的行，coolwarm范围±0.65，缺失色 `#efefef`，无显著性黑点。保留CDC6等当前基因标注；MKI67不在当前候选集合中，不添加虚构行。

## 依赖和旧代码

Python依赖见 `requirements.txt`。另需Java/Juicer Tools、UCSC liftOver、bedtools和可运行BIC-seq2镜像的Docker。R需要HiCDCPlus及相关Bioconductor包、mgcv；环境由运行者选择，不在代码中绑定某个conda路径。参考文件位置见输入清单。

`1.CNV_correction` 原05–09五个代码已删除；依赖它们的旧GO/Figure J包装脚本同步移除。独立基因注释、DEG匹配和旧convergence工具移至 `2.CN_neutral_analysis/optional/`，不参与本流程。新的cell cycle参考基因表独立保留，不再依赖旧Figure J输出目录。
