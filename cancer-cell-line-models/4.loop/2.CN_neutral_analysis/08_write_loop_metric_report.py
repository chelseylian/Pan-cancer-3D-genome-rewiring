#!/usr/bin/env python3
from pathlib import Path
import pandas as pd

HERE = Path("output/4.loop/HiNT_CNV/06_loop_metrics")
I = HERE


def main():
    l = pd.read_csv(HERE / "CN_neutral_loop_length_tests_vs_control.csv")
    i = pd.read_csv(I / "CN_neutral_loop_intensity_tests_vs_control.csv")
    out = HERE / "CN_neutral_loop_length_intensity_upregulation_vs_control.txt"
    with out.open("w") as f:
        f.write("Pan-cancer cell-line CN-neutral loop length and intensity analysis\n")
        f.write("===============================================================\n\n")
        f.write(
            "CNV mask: 100-kb HiNT relative-CNV calls using the official |log2 ratio| >= 0.3 cutoff. A loop was excluded when either anchor overlapped a CNV-altered bin.\n"
        )
        f.write(
            "Within each group, all valid cis loops were pooled. Control was compared with each cancer group using a two-sided Mann-Whitney U test.\n"
        )
        f.write(
            "Upregulation percentage = (cancer-group mean - Control mean) / Control mean × 100%. BH-FDR was calculated across the nine cancer-group comparisons within each metric.\n"
        )
        f.write(
            "The P values are loop-level pooled tests, not tests on independent cell-line means.\n\n"
        )
        f.write("LOOP LENGTH\n-----------\n")
        f.write(
            l[
                [
                    "group",
                    "n_control_loops",
                    "n_cancer_loops",
                    "fold_change_cancer_control",
                    "percent_upregulation_vs_control",
                    "P_value",
                    "BH_FDR",
                    "direction",
                    "significance",
                ]
            ].to_string(index=False)
        )
        f.write("\n\nLOOP INTENSITY\n--------------\n")
        f.write(
            i[
                [
                    "group",
                    "n_control_loops",
                    "n_cancer_loops",
                    "fold_change_cancer_control",
                    "percent_upregulation_vs_control",
                    "P_value",
                    "BH_FDR",
                    "direction",
                    "Cohens_d",
                    "significance",
                ]
            ].to_string(index=False)
        )
        f.write("\n")
    print(out)


if __name__ == "__main__":
    main()
