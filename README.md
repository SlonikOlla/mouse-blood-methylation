# External validation of adult mouse blood methylation

## Design

The discovery data and windows came from GSE80672. The frozen atlas contains 205 original autosomal 500-bp windows with discovery FDR at most 5% and at least eight percentage points of change per 24 months. The 20-window ridge model was fitted on all 141 discovery adults, ranking complete-case windows by the absolute batch-adjusted discovery statistic and spacing entries by at least 1 kb. The model, window membership and test rules were frozen before scoring external methylation. Missing predictor windows were replaced by their discovery means. The primary score required at least 16 of 20 windows. The 12-window cutoff is a sensitivity analysis.

The external source is the in-house UCLA portion of GEO GSE120132 (GPL21103, distinct BioProject PRJNA491712). Seventy-two blood samples have separate GEO, BioSample, SRA experiment and mouse IDs in the GEO matrix. The primary stratum has 16 adult male C57BL/6J mice aged 10–20 months. The independent adult female stratum has 12 mice aged 11.11–21.28 months. The adult BALB/cByJ age labels only have two distinct ages and were ineligible for the prespecified three-age regional slope check. Samples younger than three months enter sensitivities only. Exact external sample-level sequencing batch was unavailable in the public manifest.

CGfinal records contain pooled strand counts at mm10 reference CpG-C positions. The extracted sample tables contain chromosome, 1-based CpG-C, methylated read count and total read count. Scoring uses read counts rather than rounded methylation frequency. Region coordinates are zero-based, end-exclusive. The region mean uses original frozen CpGs at five or more reads and requires at least two-thirds of its CpGs per mouse. Directional age-slope tests use HC3 regression and Benjamini–Hochberg correction across testable regions within each stratum. Tests require coverage in at least 80% of the stratum, at least eight measured mice and at least three distinct ages.

## Results and reproduction

Start with `results/region_summary.csv`, `results/prediction_summary.csv` and `results/three_male_hits_fixed_CpGs.csv`. Two regions passed the separate male and female directional FDR thresholds. The coverage sensitivity used exactly the same CpGs in all 28 adult C57BL/6J mice. These data support targeted follow-up in a further dataset. The regional age predictor was male-trained and its calibration shifted in the external females. Strict published clock prediction used all 90 CpGs, with a separate one-read-per-site sensitivity. External coverage prevented that comparison. Missing loci were not filled with external age-dependent estimates.

From the extracted folder, with Python, NumPy, pandas, SciPy, scikit-learn and openpyxl:

```bash
sha256sum -c age_external/frozen.sha256
python age_external/validate.py
python age_external/check_regions.py
```

The archive includes the exact targeted external read counts, public GEO matrix, GEO-derived manifest, frozen model tables and main results. `manifest.py` and `extract_external.py` describe the upstream GEO imports. To regenerate the targeted counts, download each manifest URL to `age_external/cgfinal/<GSM>.gz`, then run `extract_external.py`. Regenerating the original frozen training from scratch also requires the earlier GSE80672 Regional Convergence results, methylation/coverage archive, and mm10 reference. Paths are relative to their original layout.

The targeted same-series intervention tests are exploratory. They are stored in `two_regions_intervention_tests.csv` and use the frozen two-region result as a follow-up target list. The included source script uses prior GSE80672 sample data and the supplemental flow-cell table (mmc3.xlsx). It reads the five new matched C57BL/6 calorie-restriction sample files from the URLs in `diet_download.tsv`. Tests report the intervention minus control methylation shift and use a one-sided direction opposite to the age slope. Adjustments use the reported sequencing pools and sex where available. Batch-aliased contrasts are left blank. The GHR clock audit applies published CpG weights to the 26 original GHR methylomes and compares the same mice after omitting both chromosome 15 clock terms. It does not estimate ancestry effects on the other clock terms.

## Sources

- [GSE120132](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE120132)
- [GSE80672](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE80672)
- [Petkovich et al., 2017](https://doi.org/10.1016/j.cmet.2017.03.016), original clock weights from Table S3, included as publisher4.xlsx
- [GSE225171](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE225171), candidate single-cell blood methylation cohort for targeted cell-type follow-up

## Sorted immune-cell follow-up

The independent Babraham RRBS series GSE225166 contains paired B-cell, CD4 T-cell and CD8 T-cell preparations from ten mice across five age groups (3, 6, 9, 15 and 24 months). The mouse is the unit within each subset. See `sc/sorted_manifest.csv` and `sc/sorted_targeted_calls.csv`. Run `python age_external/sc/sorted_cells.py` to reproduce the results from the bundled counts. This reads the published sorted-cell libraries in preference to treating individual single cells as independent mice.

All three frozen chr1 CpGs were covered at five reads or more in every sorted library. Only two of five chr2 CpGs were covered, below the frozen threshold. The chr1 reference-C analysis gave a decrease with age in CD4 T cells, but the association weakened when both strands were pooled. The small within-subset models use age as the predictor and provide exploratory evidence. They do not decompose whole-blood effects into cell-composition and within-cell contributions.

The RefSeq context table reports overlaps and nearest transcription start sites for the three male replication hits. Transcript overlap supplies genomic context, without demonstrating regulation or establishing a pathway. The two shared regions are too few for pathway enrichment. The GSE225166 sorted libraries come from the study by [Bonder et al.](https://doi.org/10.1038/s41467-024-51833-5).
