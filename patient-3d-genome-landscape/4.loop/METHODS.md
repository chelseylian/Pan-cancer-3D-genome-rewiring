# CNV filtering methods retained in the final workflow

Full-depth allValidPairs are summarized in non-overlapping 50-kb and 100-kb bins. HiNT models GC, mappability and restriction-site density with a Poisson GAM; BIC-seq2 segmentation uses the retained project settings. Relative segment signals are not interpreted as absolute copy number.

The primary final setting is 100 kb, with relative gain/loss cutoff ±0.3. A same-direction event requires at least two tumor samples; events present in a strict majority of normal samples are removed as recurrent reference artifacts. A differential loop is CNV-associated if either anchor overlaps the cancer-level mask; only loops with both anchors neutral continue to the final analyses.

The scripts in `00_cnv_filtering` are the retained CNV implementation and were moved without changing their core filtering logic. The downstream modules read the resulting `03_CN_neutral_loops/{cancer}/res_100kb/` files.
