#!/usr/bin/env python3
"""Bootstrap 95% CI for cancer-vs-control mean upregulation percentages."""

from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path("output/4.loop/HiNT_CNV/06_loop_metrics")
I = HERE
GROUPS = ["BRCA", "GBM", "NSCLC", "OS", "OV", "PRAD", "LAML", "MCL", "T_ALL"]
RNG = np.random.default_rng(20260927)
N = 10000


def run(metric, folder, valuecol):
    tab = pd.read_csv(folder / f"all_CN_neutral_loop_{metric}_by_group.tsv", sep="\t")
    c = tab.loc[tab.group.eq("Control"), valuecol].to_numpy(float)
    rows = []
    for g in GROUPS:
        x = tab.loc[tab.group.eq(g), valuecol].to_numpy(float)
        b = np.empty(N)
        for i in range(N):
            b[i] = (
                RNG.choice(x, len(x), replace=True).mean()
                / RNG.choice(c, len(c), replace=True).mean()
                - 1
            ) * 100
        rows.append(
            {
                "metric": metric,
                "group": "T-ALL" if g == "T_ALL" else g,
                "n_control_loops": len(c),
                "n_cancer_loops": len(x),
                "mean_upregulation_percent": (x.mean() / c.mean() - 1) * 100,
                "CI95_lower_percent": np.percentile(b, 2.5),
                "CI95_upper_percent": np.percentile(b, 97.5),
                "bootstrap_replicates": N,
                "method": "independent loop-level percentile bootstrap",
            }
        )
    return pd.DataFrame(rows)


def main():
    l = run("length", HERE, "loop_length_Mb")
    i = run("intensity", I, "loop_intensity")
    out = pd.concat([l, i], ignore_index=True)
    out.to_csv(HERE / "CN_neutral_mean_upregulation_95CI.tsv", sep="\t", index=False)
    i.to_csv(I / "CN_neutral_mean_upregulation_95CI.tsv", sep="\t", index=False)
    with open(HERE / "CN_neutral_mean_upregulation_95CI_report.txt", "w") as f:
        f.write("95% confidence intervals for mean cancer-vs-control upregulation\n")
        f.write("==============================================================\n")
        f.write("Estimate: (cancer mean - Control mean) / Control mean × 100%.\n")
        f.write(
            "CI: independent loop-level percentile bootstrap with 10,000 replicates and fixed seed 20260927. The interval treats pooled loops as independent observations and therefore does not account for between-cell-line clustering.\n\n"
        )
        f.write(out.to_string(index=False))
        f.write("\n")


if __name__ == "__main__":
    main()
