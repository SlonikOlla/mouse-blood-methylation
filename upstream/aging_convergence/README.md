# GSE80672 regional convergence screen

The report and results use the 538,840-CpG matrix from the preceding adult-age validation. This pilot selects strand-consistent autosomal cytosine positions matching mm10 CG. It uses a common pre-model coverage universe, fixed 500-bp windows containing ≥3 eligible CpGs, CpGs with depth ≥5, and an HC3 variance approximation per site or window. DMC tests require coverage in all analyzed mice. Window methylation is a per-mouse average across CpGs meeting depth, with at least two thirds of the region's CpGs required in each mouse. Alternate window boundaries and a ≥10 depth threshold test sensitivity.

Each contrast has its own tested-unit FDR. Interventions are scored in the direction opposite the independent adult age slopes. Convergence uses the maximum of each component's one-sided P value, followed by correction within the eligible adult age atlas. Sample-level directional scores and competitive, promoter-linked mouse Reactome tests use permutation within exact sex, age and recorded flow-cell strata. A sequencing-pool adjustment is distinct from holding out disjoint individual flow cells.

## Result tables

- `*_CpG_tests.csv.gz` and `DMC_counts.csv` contain single-CpG contrasts and summary counts.
- `*_windows.csv.gz` contain primary and sensitivity region fits. Coordinates are 0-based, half-open. Age effects are beta units per month, while intervention effects are group differences in beta units.
- `GHR_significant_windows_sensitivity.csv` contains all primary GHR Q≤0.05 windows, same-direction overlap under alternate windows or coverage, distance from Ghr on chromosome 15, and flow-cell-F-only fits.
- `anti_age_score_tests.csv` and `*_scores.csv` give the direction-aligned methylation tests and per-mouse scores.
- `all_significant_age_regions_Reactome.csv` contains the 19 eligible pathway tests, with each pathway compared with the other tested promoter-linked genes. The large-effect atlas yielded no eligible pathway with ≥3 genes. This pilot annotates promoter overlaps. Distal-enhancer inference and sorted-cell analyses were outside this screen.
- `continuous_age_*.csv` gives held-out predictions, training-fold-selected 20-region panels and metrics. Age groups and disjoint sequencing-flow-cell groups were held out in separate screens. Published clock scores were evaluated as released and with training-fold recalibration. The original clock has an in-cohort advantage.
- `intervention_manifest.csv` gives the GHR, Snell and matched 27-month B6D2F1 groups.

## Reproduction

Keep the archive's file layout. Put the separately delivered `GSE80672_C57BL6_Methylation_and_Coverage.npz` in the archive root. The archive includes the adult manifest, published clock scores, GEO series metadata and a mouse-only snapshot of the Reactome gene mapping. Fetch the public sequencing data and remaining references, then rerun.

```bash
mkdir -p aging_validation/supp aging_validation/calls aging_convergence/ref
curl -fL 'https://ars.els-cdn.com/content/image/1-s2.0-S1550413117301687-mmc3.xlsx' -o aging_validation/supp/publisher3.xlsx
curl -fL 'https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/mm10.2bit' -o aging_convergence/ref/mm10.2bit
curl -fL 'https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/ncbiRefSeq.txt.gz' -o aging_convergence/ref/ncbiRefSeq.txt.gz
curl -fL 'https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/ncbiRefSeqLink.txt.gz' -o aging_convergence/ref/ncbiRefSeqLink.txt.gz
python -c "import numpy as np; x=np.load('GSE80672_C57BL6_Methylation_and_Coverage.npz',allow_pickle=False); np.savetxt('aging_validation/source/student.ids',x['ID_REF'],fmt='%s')"
g++ -O3 -std=c++17 aging_validation/extract.cpp -lz -o aging_validation/extract
python aging_convergence/fetch.py
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python aging_convergence/analyze.py
python aging_convergence/pathways.py
python aging_convergence/sensitivity.py
python aging_convergence/continuous_age.py
```

Sources include [GEO GSE80672](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE80672), [Petkovich et al.](https://doi.org/10.1016/j.cmet.2017.03.016), [UCSC mm10](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/), and [Reactome](https://reactome.org/download-data). This is an exploratory same-series analysis. It does not measure a genotype effect on the longitudinal pace of aging. No locus was independently validated here.
