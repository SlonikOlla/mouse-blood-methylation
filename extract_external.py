from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import pandas as pd

here=Path(__file__).resolve().parent
frozen=here/'frozen'
clock=pd.read_excel(here/'publisher4.xlsx',header=3,usecols=['Chromosome','Position','Weight'])
clock.columns=['chr','pos','weight']
assert len(clock)==90 and not clock.duplicated(['chr','pos']).any()
clock.to_csv(frozen/'clock90.csv',index=False)
targets=pd.concat([pd.read_csv(frozen/'region_cpgs.csv')[['chr','pos']],clock[['chr','pos']]]).drop_duplicates()
targets.to_csv(here/'target.tsv',sep='\t',index=False,header=False)
out=here/'external_calls'
out.mkdir(exist_ok=True)

def process(gsm):
    raw=here/'cgfinal'/f'{gsm}.gz'
    with subprocess.Popen(['gzip','-dc',raw],stdout=subprocess.PIPE) as stream:
        with (out/f'{gsm}.tsv').open('w') as handle:
            scan=subprocess.run(['awk','BEGIN{OFS="\t"} NR==FNR{want[$1,$2]=1;next} (($1,$3) in want){print $1,$3,$4,$5}',here/'target.tsv','-'],stdin=stream.stdout,stdout=handle,check=True)
        assert stream.wait()==0

samples=pd.read_csv(here/'GSE120132_blood_manifest.csv')
with ThreadPoolExecutor(max_workers=8) as pool:
    list(pool.map(process,samples.gsm))
