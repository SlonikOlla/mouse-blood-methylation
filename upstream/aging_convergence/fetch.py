from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import urlsplit
import subprocess
import openpyxl
import pandas as pd

r=Path(__file__).resolve().parent
av=r.parent/'aging_validation'
m=pd.read_csv(av/'source/geo_all.csv')
m=m[m['genetic condition'].isin(['Snell Dwarf','Snell Dwarf Control','GHRKO','GHRKO WT']) | (m.strain.eq('B6D2F1') & pd.to_numeric(m['age (years)'],errors='coerce').eq(27))].copy()
rows=list(openpyxl.load_workbook(av/'supp/publisher3.xlsx',data_only=True).active.values)
lookup={}
for i,row in enumerate(rows):
    if row[0]!='Adaptor': continue
    end=next(j for j in range(i+1,len(rows)) if rows[j][0]=='Flow Cell(s)')
    for j in range(i+1,end):
        for k,x in enumerate(rows[j][1:],1):
            if isinstance(x,str): lookup[x.casefold()]=(row[k],rows[end][k])
m['flow']=m.title.str.casefold().map({k:v[1] for k,v in lookup.items()})
m['library']=m.title.str.casefold().map({k:v[0] for k,v in lookup.items()})
m['age_months']=m['age (years)'].astype(float)
assert len(m)==58 and m.flow.notna().all()
m.to_csv(r/'intervention_manifest.csv',index=False)
calls=r/'calls'
calls.mkdir(exist_ok=True)
def fetch(row):
    u=urlsplit(row.supplementary_file_1)
    assert u.hostname=='ftp.ncbi.nlm.nih.gov'
    source=av/'source'/Path(u.path).name
    if not source.exists():
        temp=source.with_suffix('.download')
        subprocess.run(['curl','-fsSL','--retry','3','--max-time','90','https://ftp.ncbi.nlm.nih.gov'+u.path,'-o',temp],check=True)
        temp.replace(source)
    out=calls/(row.geo_accession+'.bin')
    if not out.exists():
        temp=out.with_suffix('.partial')
        subprocess.run([av/'extract',av/'source/student.ids',source,temp],check=True,stdout=subprocess.DEVNULL)
        temp.replace(out)
    assert out.stat().st_size==538840*8
    print(row.geo_accession,flush=True)
with ThreadPoolExecutor(max_workers=10) as pool:
    list(pool.map(fetch,m.itertuples()))
