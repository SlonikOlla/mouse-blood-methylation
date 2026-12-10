"""Refit the regional age slopes while omitting each observed age group."""
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
data = pd.read_csv(root / "checks/results/eight_cpg_mouse_counts.tsv", sep="\t")
data = data[data.group.str.startswith("GSE120132")].copy()
assert (data.depth >= 5).all()
data["sex"] = data.group.map({"GSE120132 males": "male", "GSE120132 females": "female"})
data["methylation_pp"] = 100 * data.methylated / data.depth
sites = data.groupby(["sex", "gsm", "age", "region"]).pos.nunique()
assert set(sites.xs("Frmd5", level="region")) == {5}
assert set(sites.xs("Pfkfb2", level="region")) == {3}
means = data.groupby(["sex", "gsm", "age", "region"], as_index=False).methylation_pp.mean()
counts = means[["sex", "gsm", "age"]].drop_duplicates()
counts = counts.groupby(["sex", "age"]).size().rename("n_mice").reset_index()
counts.to_csv(root / "Thompson_age_group_counts.csv", index=False)
rows = []
for (sex, region), mice in means.groupby(["sex", "region"]):
    for excluded in [None, *sorted(mice.age.unique())]:
        subset = mice if excluded is None else mice[mice.age.ne(excluded)]
        age = subset.age.to_numpy()
        slope, _ = np.polyfit(age / 10, subset.methylation_pp.to_numpy(), 1)
        rows.append({"sex": sex, "region": region,
                     "analysis": "full" if excluded is None else "leave_one_age_group_out",
                     "omitted_age_months": excluded,
                     "n_omitted": len(mice) - len(subset), "n_retained": len(subset),
                     "n_ages_retained": len(set(age)),
                     "min_age_retained_months": min(age), "max_age_retained_months": max(age),
                     "slope_pp_per_10_months": slope})
results = pd.DataFrame(rows)
assert results.slope_pp_per_10_months.lt(0).all()
results.to_csv(root / "Mouse_Blood_Supplementary_Data_2.csv", index=False, na_rep="NA")
print(counts.to_string(index=False))
print(results.to_string(index=False))
