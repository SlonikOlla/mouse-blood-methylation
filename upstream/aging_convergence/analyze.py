from pathlib import Path
from collections import defaultdict
import struct
import numpy as np
import pandas as pd
from scipy import stats, sparse

root=Path(__file__).resolve().parent
av=root.parent/'aging_validation'
out=root/'results'
out.mkdir(exist_ok=True)

def reference_mask(file,chrom,pos):
    b=np.memmap(file,mode='r',dtype='u1')
    endian='>' if bytes(b[:4])==b'\x1aA\x27C' else '<'
    signature,version,num,_=struct.unpack_from(endian+'4I',b,0)
    if signature!=0x1A412743 or version!=0: raise ValueError('Invalid 2bit file')
    locations={}
    address=16
    for _ in range(num):
        length=int(b[address])
        name=bytes(b[address+1:address+1+length]).decode()
        address+=1+length
        locations[name]=struct.unpack_from(endian+'I',b,address)[0]
        address+=4
    good=np.zeros(len(pos),dtype=bool)
    for c in np.unique(chrom):
        i=np.flatnonzero(chrom==c)
        a=locations[c]
        size,nb=struct.unpack_from(endian+'2I',b,a)
        noff=a+8
        nstarts=np.frombuffer(b,dtype=endian+'u4',count=nb,offset=noff)
        nends=nstarts.astype('i8')+np.frombuffer(b,dtype=endian+'u4',count=nb,offset=noff+4*nb)
        a=noff+8*nb
        nmask=struct.unpack_from(endian+'I',b,a)[0]
        offset=a+8+8*nmask
        z=pos[i]-1
        if max(z+1)>=size: raise ValueError(c)
        def decode(j):
            return (b[offset+j//4]>>(2*(3-j%4)))&3
        q=(decode(z)==1)&(decode(z+1)==3)
        for j in (z,z+1):
            prev=np.searchsorted(nstarts,j,side='right')-1
            if nb: q &= (prev<0)|(j>=nends[np.maximum(prev,0)])
        good[i]=q
    return good

f=np.load(root.parent/'GSE80672_C57BL6_Methylation_and_Coverage.npz',allow_pickle=False)
m0=pd.read_csv(av/'source/manifest.csv').set_index('geo_accession').loc[f['geo_accession']].reset_index()
m1=pd.read_csv(root/'intervention_manifest.csv')
ids=f['ID_REF']
p=pd.Series(ids).str.extract(r'NC_000(\d+)\.\d+\|:(\d+)$')
a=np.flatnonzero(p[0].astype(float).between(67,85))
ch=('chr'+(p.iloc[a,0].astype(int)-66).astype(str)).to_numpy()
po=p.iloc[a,1].astype(int).to_numpy()
canonical=reference_mask(root/'ref/mm10.2bit',ch,po)
a=a[canonical]
sites=pd.DataFrame({'id':ids[a],'chr':ch[canonical],'pos':po[canonical]})
print('Canonical autosomal CpGs',len(a),flush=True)
assert sites[['chr','pos']].drop_duplicates().shape[0]==len(sites)
which=np.flatnonzero(m0.adult)
adult_beta=(f['methylated_reads'][np.ix_(which,a)]/f['coverage'][np.ix_(which,a)]).astype('f4')
adult_d=f['coverage'][np.ix_(which,a)]
m0=m0.iloc[which].reset_index(drop=True)
m0['flow']=m0.flow_cells
m0['gender']='Male'
beta0=[]
depth0=[]
for gsm in m1.geo_accession:
    x=np.fromfile(root/'calls'/f'{gsm}.bin',dtype=[('b','<f4'),('d','<u4')])[a]
    beta0.append(x['b'])
    depth0.append(x['d'])
beta1=np.stack(beta0)
dep1=np.stack(depth0)
models={'age':(m0,adult_beta,adult_d,m0.age_months.to_numpy(),'age_months',False)}
for name,labels,condition in [
    ('GHR',('GHRKO','GHRKO WT'),'genetic condition'),
    ('Snell',('Snell Dwarf','Snell Dwarf Control'),'genetic condition'),
    ('B6D2F1_CR',('Calorie Restricted','standard'),'diet')]:
    sel=m1[condition].isin(labels)
    if name=='B6D2F1_CR': sel&=m1.strain.eq('B6D2F1')
    m=m1[sel].reset_index(drop=True)
    models[name]=(m,beta1[sel],dep1[sel],m[condition].eq(labels[0]).to_numpy(dtype=float),name,True)

def design(m,target,genotype):
    vars={'flow':m.flow}
    if m.gender.nunique()>1: vars['gender']=m.gender
    nuisance=pd.get_dummies(pd.DataFrame(vars),drop_first=True,dtype=float).to_numpy()
    if genotype and m.age_months.nunique()>1:
        nuisance=np.column_stack((nuisance,m.age_months.to_numpy()-m.age_months.mean()))
    x=np.column_stack((np.ones(len(m)),target,nuisance))
    if np.linalg.matrix_rank(x)!=x.shape[1]: raise ValueError('Non-estimable model')
    return x

def fit(x,data):
    # Columns are complete-case features. HC3 variance accounts for unequal precision among mice.
    if not np.isfinite(data).all(): raise ValueError('Non-finite model input')
    inv=np.linalg.pinv(x)
    b=inv @ data
    res=data-x @ b
    hat=np.sum(x*inv.T,axis=1)
    df=len(x)-x.shape[1]
    se=np.sqrt((inv[1]**2) @ ((res/(1-hat[:,None]))**2))
    t=np.divide(b[1],se,out=np.zeros_like(se),where=se>1e-10)
    return b[1],se,2*stats.t.sf(abs(t),df),df

def result(x,data,called):
    n=data.shape[1]
    rows=np.flatnonzero(called)
    est=np.full((n,3),np.nan)
    for k in range(0,len(rows),12000):
        j=rows[k:k+12000]
        b,se,p,df=fit(x,data[:,j])
        est[j]=np.column_stack((b,se,p))
    q=np.full(n,np.nan)
    q[rows]=stats.false_discovery_control(est[rows,2])
    return est,q,df

def group_sites(width,offset,depth_cut):
    select=np.ones(len(sites),dtype=bool)
    for (m,b,d,y,_,g) in models.values():
        for cls in (np.unique(y) if g else [None]):
            dd=d if cls is None else d[y==cls]
            select &= (dd>=depth_cut).mean(axis=0)>=.8
    tilebase=(sites.pos.to_numpy()-1+offset)//width*width-offset
    frame=sites[['chr']].assign(start=tilebase)
    frame['end']=frame.start+width
    frame['start']=frame.start.clip(lower=0)
    idx=np.flatnonzero(select)
    groups,comb=pd.factorize(pd.MultiIndex.from_frame(frame.iloc[idx]),sort=True)
    cnt=np.bincount(groups)
    keep=np.flatnonzero(cnt>=3)
    tbl=pd.DataFrame(comb.tolist(),columns=['chr','start','end']).iloc[keep].reset_index(drop=True)
    tbl['n_CpGs']=cnt[keep]
    mapping=np.full(len(cnt),-1,dtype=int)
    mapping[keep]=np.arange(len(keep))
    valid=mapping[groups]>=0
    cropped=idx[valid]
    membership=sparse.csr_matrix((np.ones(valid.sum(),dtype='f4'),(mapping[groups[valid]],np.arange(valid.sum()))),shape=(len(keep),valid.sum()))
    return tbl,membership,cropped

def conjunction(a, names):
    sub=a[names].to_numpy()
    mask=np.isfinite(sub).all(axis=1)
    v=np.full(len(a),np.nan)
    v[mask]=sub[mask].max(axis=1)
    q=v.copy()
    q[mask]=stats.false_discovery_control(v[mask])
    return v,q

def permute_module(x,y,nuisance_group,scores,n_perm=9999):
    # Randomize treatment labels inside exact recorded nuisance strata.
    rng=np.random.default_rng(7405)
    groups=[np.flatnonzero(nuisance_group==s) for s in np.unique(nuisance_group)]
    proj=np.eye(len(y))-x[:,[0]+list(range(2,x.shape[1]))]@np.linalg.pinv(x[:,[0]+list(range(2,x.shape[1]))])
    score=proj@scores
    yr=proj@y
    est=(yr@score)/(yr@yr)
    reps=np.repeat(y[:,None],n_perm,axis=1)
    for index in groups:
        if len(index)>1:
            order=np.argsort(rng.random((len(index),n_perm)),axis=0)
            reps[index]=y[index][order]
    pr=proj@reps
    denominator=(pr**2).sum(axis=0)
    fit_perm=(score@pr)/denominator
    return float(est),float((1+np.count_nonzero(fit_perm>=est))/(n_perm+1))

def windows(width,offset,cut,stem):
    tab,mem,cols=group_sites(width,offset,cut)
    print('Region universe',stem,len(tab),'sites',len(cols),flush=True)
    reg_present={}
    by_model={}
    for nm,(m,b,d,y,_,g) in models.items():
        x=design(m,y,g)
        obs=d[:,cols]>=cut
        sums=(mem@np.where(obs,b[:,cols],0).T).T
        cover=(mem@obs.T).T
        called=(cover>=np.ceil((2/3)*tab.n_CpGs.to_numpy())).all(axis=0)
        by_model[nm]=np.divide(sums,cover,out=np.full_like(sums,np.nan),where=cover>=np.ceil((2/3)*tab.n_CpGs.to_numpy()))
        est,q,df=result(x,by_model[nm],called)
        tab[[f'{nm}_beta',f'{nm}_SE',f'{nm}_p']]=est
        tab[f'{nm}_q']=q
        if nm!='age':
            stat=np.divide(est[:,0],est[:,1],out=np.zeros(len(est)),where=est[:,1]>1e-10)
            tab[f'{nm}_opp_p']=np.where(called,stats.t.cdf(np.sign(tab.age_beta)*stat,df),np.nan)
        print(stem,nm,'tested',int(called.sum()),'q',int((q<=.05).sum()),flush=True)
    age=tab.age_q.le(.05)&tab.age_beta.abs().ge(.08/24)
    tab['in_age_atlas']=age
    for key,terms in [('two',['GHR','Snell']),('three',['GHR','Snell','B6D2F1_CR'])]:
        p,q=conjunction(tab.loc[age],[x+'_opp_p' for x in terms])
        tab.loc[age,key+'_p']=p
        tab.loc[age,key+'_q']=q
    # Equal contribution per window; larger scores indicate shifts opposite the adult age direction.
    summary=[]
    for nm,(m,b,d,y,_,g) in models.items():
        if nm=='age':continue
        valid=age&tab[nm+'_p'].notna()
        v=by_model[nm][:,valid]
        weights=-np.sign(tab.loc[valid,'age_beta'].to_numpy())
        score=v@weights/len(weights)
        strata=(m.flow.astype(str)+'_'+m.gender+'_'+m.age_months.astype(str)).to_numpy()
        effect,p=permute_module(design(m,y,g),y,strata,score)
        summary.append(dict(setting=stem,model=nm,n_mice=len(m),n_windows=int(valid.sum()),anti_age_delta_beta=effect,p_one_sided=p,
                            nominal_opposition=int((tab.loc[valid,nm+'_opp_p']<.05).sum())))
        pd.DataFrame({'geo_accession':m.geo_accession,'score':score,'treatment':y,'flow':m.flow}).to_csv(out/f'{stem}_{nm}_scores.csv',index=False)
    if stem=='primary':
        np.savez_compressed(root/'pathway_inputs.npz',**by_model)
    tab.to_csv(out/(stem+'_windows.csv.gz'),index=False)
    print(stem,'age atlas',int(age.sum()),'two/three',int(tab.two_q.le(.05).sum()),int(tab.three_q.le(.05).sum()),flush=True)
    print(pd.DataFrame(summary).to_string(index=False),flush=True)
    return tab,summary

summaries=[]
for width,offset,cut,stem in [(500,0,5,'primary'),(500,250,5,'shifted'),(500,0,10,'depth10')]:
    tab,s=windows(width,offset,cut,stem)
    summaries.extend(s)
s=pd.DataFrame(summaries)
primary=s.setting.eq('primary')
s.loc[primary,'BH_q_across_primary_models']=stats.false_discovery_control(s.loc[primary,'p_one_sided'])
s.to_csv(out/'anti_age_score_tests.csv',index=False)

summary=[]
for nm,(m,b,d,y,_,g) in models.items():
    x=design(m,y,g)
    est,q,df=result(x,b,(d>=5).all(axis=0))
    good=np.isfinite(q)
    z=sites.loc[good].copy()
    z[['beta','SE','p']]=est[good]
    z['q']=q[good]
    z.to_csv(out/f'{nm}_CpG_tests.csv.gz',index=False)
    summary.append(dict(model=nm,n_mice=len(m),n_DMC_tested=int(good.sum()),n_DMC_q_le_05=int(sum(q<=.05))))
print(pd.DataFrame(summary).to_string(index=False),flush=True)
pd.DataFrame(summary).to_csv(out/'DMC_counts.csv',index=False)
