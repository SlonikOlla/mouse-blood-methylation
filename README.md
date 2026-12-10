# Replication of two age-associated DNA methylation regions in mouse blood

Analysis code, processed inputs, and supporting tables for a study of regional DNA methylation at *Pfkfb2* and *Frmd5* across three mouse blood cohorts. The same eight CpGs were followed from the GSE80672 discovery series through the GSE120132 and GSE224442 replication cohorts. The original parabiosis experiment provides a follow-up comparison of methylation by partner age.

## Reproduce the analyses

Use Python 3.12 and Bash. The repository includes the tables and targeted read counts needed to reproduce the principal statistical results and figures offline after installing the pinned dependencies.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
sha256sum -c INPUT_SHA256SUMS
PYTHON=python bash reproduce.sh --skip-discovery-matrix
```

For the upstream count verification, place the version-matched release asset `Mouse_Blood_Methylation_Reproducibility.zip` in the repository root. Check its checksum and extract the discovery matrix before running the full workflow.

```bash
sha256sum -c release/ASSET_SHA256SUMS
unzip -j Mouse_Blood_Methylation_Reproducibility.zip \
  Mouse_Blood_Methylation_Reproducibility/upstream/GSE80672_C57BL6_Methylation_and_Coverage.npz \
  -d upstream
sha256sum -c release/DISCOVERY_MATRIX_SHA256SUMS
PYTHON=python bash reproduce.sh
```

The genome-wide discovery screen is verified against the archived fit table. For a full refit of that screen, see the public inputs and commands in [the upstream analysis notes](upstream/aging_convergence/README.md). The exploratory B6D2F1 diet-by-age estimate and the variant lookup lie outside the offline rerun.

## Data and outputs

| File | Contents |
| --- | --- |
| `Mouse_Blood_Supplementary_Data_1.csv` | The 205 discovery candidates and the external-cohort results |
| `Mouse_Blood_Supplementary_Data_2.csv` | Thompson age-group sensitivity refits by sex and region |
| `Thompson_age_group_counts.csv` | Sample counts for each Thompson age and sex |
| `eight_CpG_published_overlap.csv` | Exact comparison with Simpson’s clock intervals and the published parabiosis site lists |
| `manuscript_sample_and_batch_crosswalk.tsv` | Sample, age, sex, and sequencing-batch crosswalk for the 201 mice |
| `checks/results/` | Per-mouse CpG counts, source crosswalk, regional and site estimates, and parabiosis sensitivity outputs |
| `art/` | Study design and individual-mouse figures |

The regional and CpG estimates use mm10 coordinates. Individual CpGs are 1-based reference cytosine positions. The 500-bp discovery windows are 0-based and half-open. Regional effects are reported as methylation percentage-point differences per 10 months where indicated.

The Thompson refits omit all mice at one observed age at a time within each sex. The parabiosis models adjust for sequencing lane within sampling stage. The age and partner-age contrasts share old isochronic controls. Available public records did not identify all pair memberships, so the archive provides the hypothetical pair analysis for the partner-age contrast as a sensitivity check.

## Sources

- Discovery and replication data. [GSE80672](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE80672), [GSE120132](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE120132), and [GSE224442](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE224442)
- Sorted-cell data. [GSE225166](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE225166)
- Published reference workbooks, retained with source attribution. [Simpson et al., Table S4](https://doi.org/10.1111/acel.13866) and [Kovalchuk and Kovalchuk, Supplementary Data](https://doi.org/10.1093/gerona/glag258)

See [citation guidance](CITATION.md) and [draft release notes](release/RELEASE_NOTES.md).
