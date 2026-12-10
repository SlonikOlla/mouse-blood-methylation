"""Compare mm10 reference-cytosine coordinates to published features and sites."""
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile
import openpyxl
import pandas as pd

root = Path(__file__).resolve().parent
source = root / "source_tables"
counts = pd.read_csv(root / "checks/results/eight_cpg_mouse_counts.tsv", sep="\t")
targets = counts[["region", "chrom", "pos"]].drop_duplicates().sort_values(["chrom", "pos"])
assert len(targets) == 8
models = openpyxl.load_workbook(source / "simpson_published.xlsx", read_only=True, data_only=True)
features = {}
for model, sheet in zip(("5kb_RegBC", "eps1000_DRegBC"), models):
    features[model] = [(f"chr{c}", a, b) for key, c, a, b, *_ in list(sheet.values)[1:]
                       if isinstance(a, int) and isinstance(b, int) and key == f"{c}:{a}:{b}"]
assert [len(v) for v in features.values()] == [35, 33]
with ZipFile(source / "para_published.zip") as archive:
    file = next(n for n in archive.namelist() if n.endswith(".xlsx"))
    para = openpyxl.load_workbook(BytesIO(archive.read(file)), read_only=True, data_only=True)
    matches = {}
    for sheet in para:
        rows = sheet.values
        header = next(rows)
        if "chr" not in header:
            continue
        ci = header.index("chr")
        pi = next(header.index(k) for k in ("pos", "pos_mm10") if k in header)
        matches[sheet.title] = {(x[ci], int(x[pi])) for x in rows if x[pi] is not None}

output = targets.copy()
for model, regions in features.items():
    output[model] = [";".join(f"{chr_}:{low}-{high}" for chr_, low, high in regions
                             if chr_ == c and low <= p <= high)
                     for c, p in zip(output.chrom, output.pos)]
output["previous_parabiosis_worksheets"] = [
    ";".join(sheet for sheet, keys in matches.items() if (c, p) in keys)
    for c, p in zip(output.chrom, output.pos)
]
assert output["previous_parabiosis_worksheets"].ne("").sum() == 1
assert output.loc[output["previous_parabiosis_worksheets"].ne(""), "pos"].item() == 121621889
assert all(output[model].ne("").sum() == 5 for model in features)
output.to_csv(root / "eight_CpG_published_overlap.csv", index=False)
print(output.to_string(index=False))
