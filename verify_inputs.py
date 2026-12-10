"""Rebuild sample crosswalk and verify the discovery fit table and eight count keys."""
import argparse
from pathlib import Path
import re
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--skip-discovery-matrix", action="store_true",
                    help="Use the bundled per-mouse counts without checking them against the full upstream NPZ.")
args = parser.parse_args()
root = Path(__file__).resolve().parent
checks = root / "checks" / "results"
counts = pd.read_csv(checks / "eight_cpg_mouse_counts.tsv", sep="\t")
records = counts.drop(columns=["region", "chrom", "pos", "methylated", "depth"]).drop_duplicates()
assert records.gsm.is_unique and len(records) == 201
assert counts.groupby("gsm").size().eq(8).all()
records["sex"] = np.where(records.group.str.contains("female") | records.group.eq("GSE224442"), "female", "male")
records["accession"] = records.group.str.split().str[0]
ext = pd.read_csv(root / "inputs/external/age_external/GSE120132_blood_manifest.csv")
ext = ext[["gsm", "mouse", "biosample", "sra", "url"]].rename(columns={"mouse": "thompson_mouse_id", "url": "thompson_calls_url"})
para = pd.read_csv(checks / "parabiosis_public_sample_crosswalk.tsv", sep="\t").rename(columns={"geo_accession": "gsm", "RRBS library No.": "publisher_RRBS_library"})
records = records.merge(ext, on="gsm", how="left", validate="one_to_one")
records = records.merge(para[["gsm", "publisher_sample_ID", "publisher_age_months", "publisher_RRBS_library", "publisher_RRBS_outlier"]],
                        on="gsm", how="left", validate="one_to_one")
records.to_csv(root / "manuscript_sample_and_batch_crosswalk.tsv", sep="\t", index=False, na_rep="NA")
assert records[records.accession.eq("GSE120132")].batch.isna().all()

screen = pd.read_csv(root / "inputs/discovery/aging_convergence/results/primary_windows.csv.gz")
testable = screen.age_p.notna()
assert len(screen) == 33734 and testable.sum() == 23030
q = false_discovery_control(screen.loc[testable, "age_p"])
np.testing.assert_allclose(q, screen.loc[testable, "age_q"], rtol=1e-9, atol=1e-12)
selected = screen.age_q.le(.05) & (screen.age_beta.abs() * 24).ge(.08)
assert screen.age_q.le(.05).sum() == 10229
assert selected.sum() == 205 and selected.equals(screen.in_age_atlas)

if not args.skip_discovery_matrix:
    npz_name = "GSE80672_C57BL6_Methylation_and_Coverage.npz"
    npz_path = root / "upstream" / npz_name
    if not npz_path.is_file():
        parser.exit(2, f"Missing {npz_path.name}. Restore it from the release asset as described in README.md. "
                       "For the repository-only run, use --skip-discovery-matrix.\n")
    with np.load(npz_path, allow_pickle=False) as data:
        mice = {g: i for i, g in enumerate(data["geo_accession"])}
        target_counts = counts[counts.group.eq("GSE80672 adult males")]
        wanted = set(zip(target_counts.chrom, target_counts.pos))
        sites = {}
        pattern = re.compile(r"NC_000(\d+)\.\d+\|:(\d+)$")
        for i, name in enumerate(data["ID_REF"]):
            match = pattern.search(name)
            if match:
                nc, pos = map(int, match.groups())
                key = (f"chr{nc - 66}", pos)
                if key in wanted:
                    assert key not in sites
                    sites[key] = i
        assert set(sites) == wanted
        rows = [mice[gsm] for gsm in target_counts.gsm]
        cols = [sites[c, p] for c, p in zip(target_counts.chrom, target_counts.pos)]
        for source, target in [("methylated_reads", "methylated"), ("coverage", "depth")]:
            np.testing.assert_array_equal(data[source][rows, cols], target_counts[target])
    print("Verified all discovery eight-CpG count lookups against the upstream matrix.")
else:
    print("Skipped the upstream matrix comparison. The analysis uses the bundled per-mouse counts.")
print("Verified the 205-region discovery screen and the 201-mouse sample crosswalk.")
