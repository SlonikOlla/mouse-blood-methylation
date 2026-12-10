from pathlib import Path
import re
import pandas as pd
import openpyxl
p=Path(__file__).resolve().parent
files=list((p/'source/zhang_assets').glob('*.xlsx'))
book=openpyxl.load_workbook(next(f for f in files if 'MOESM2_' in f.name),read_only=True,data_only=True)
rows=list(book.worksheets[0].values)
s=pd.DataFrame(rows[2:],columns=rows[1])
s=s[s['Tissue Type'].eq('blood') & s['RRBS sample ID'].str.match(r'BldBZ\d+',na=False)].copy()
m=pd.read_csv(p.parent/'locus_audit/output/GSE224442_manifest.tsv',sep='\t').query("tissue=='blood'").copy()
m['RRBS sample ID']=m.supplementary_file_1.str.extract(r'_(BldBZ\d+)_')
cross=m[['geo_accession','mouseid','age (years)','source_name_ch1','RRBS sample ID']].merge(s,on='RRBS sample ID',validate='one_to_one')
assert len(cross)==32 and cross.ID.is_unique
cross=cross.rename(columns={'ID':'publisher_sample_ID','Is outlier RRBS':'publisher_RRBS_outlier','Age/month':'publisher_age_months'})
cross.to_csv(p/'results/parabiosis_public_sample_crosswalk.tsv',sep='\t',index=False)
print(cross[['geo_accession','mouseid','publisher_sample_ID','RRBS sample ID','publisher_age_months','publisher_RRBS_outlier']].to_string(index=False))
