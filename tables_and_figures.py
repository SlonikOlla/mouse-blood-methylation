from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

p=Path(__file__).resolve().parent
art=p/'art'
check=p/'checks/results'
ext=p/'inputs/external/age_external'
disc=p/'inputs/discovery/aging_convergence/results'
x=pd.read_csv(disc/'primary_windows.csv.gz')
f=pd.read_csv(ext/'frozen/age_atlas.csv').set_index('window_index')
a=x.loc[x.in_age_atlas].copy()
assert len(a)==205
pd.testing.assert_index_equal(f.index,a.index,check_names=False)
cols=['chr','start','end','n_CpGs','age_beta','age_SE','age_p','age_q']
data=a[cols].rename(columns={'chr':'chromosome_mm10','start':'window_start_0based','end':'window_end_exclusive','age_beta':'discovery_beta_fraction_per_month','age_SE':'discovery_HC3_SE','age_p':'discovery_p_two_sided','age_q':'discovery_q'}).copy()
data.index.name='window_index'
for sex,src in [('males','primary_B6_adult_male_replication.csv'),('females','secondary_B6_adult_female_replication.csv')]:
 t=pd.read_csv(ext/'results'/src).set_index('window_index').reindex(a.index)
 assert t['age_beta'].notna().all()
 data=data.join(t[['n_external','external_coverage','external_beta','external_SE','p_directional','q_directional']].add_prefix(sex+'_'))
data['replicated_in_both_sexes']=data.males_q_directional.le(.05)&data.females_q_directional.le(.05)
assert set(data[data.replicated_in_both_sexes].index)=={1174,18186}
data.to_csv(p/'Mouse_Blood_Supplementary_Data_1.csv',na_rep='NA')

plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})
navy='#244D70'
green='#15685E'
purple='#76519B'
fig,ax=plt.subplots(figsize=(7.1,3.3))
ax.set(xlim=(0,1),ylim=(0,1));ax.axis('off')
panels=[
 (0.02,navy,'Discovery','GSE80672','141 adult males\n3–35 months\n\nStandard-diet age series\nAge regression'),
 (0.35,green,'External cohort 1','GSE120132','16 males, 10–20 months\n12 females, 11.1–21.3 months\n\nAge regression within sex'),
 (0.68,purple,'External cohort 2','GSE224442','32 female blood profiles\n16 at each sampling stage\n\nAge contrast: 6 young vs. 5 old ISO\nPartner age: 5 old HET vs. 5 old ISO'),
]
for left,color,title,geo,body in panels:
 ax.add_patch(FancyBboxPatch((left,.28),.30,.65,boxstyle='round,pad=.007,rounding_size=.016',facecolor='#F7F9FC',edgecolor=color,linewidth=1.1))
 ax.text(left+.017,.865,title,fontsize=11,fontweight='bold',color=color,va='center')
 ax.text(left+.017,.775,geo,fontsize=10,fontweight='bold',color='#19232D',va='center')
 ax.text(left+.017,.695,body,fontsize=8.35,linespacing=1.42,color='#19232D',va='top')
for left,right,text in [(.17,.50,'205 candidate windows'),(.50,.83,'2 regions, 8 CpGs')]:
 ax.annotate('',xy=(right,.135),xytext=(left,.135),arrowprops=dict(arrowstyle='-|>',lw=1.2,color='#546573'))
 ax.text((left+right)/2,.075,text,ha='center',va='center',fontsize=9.1)
 for a0 in (left,right):
  ax.plot([a0,a0],[.14,.28],color='#546573',lw=.8)
fig.subplots_adjust(left=.015,right=.99,top=.99,bottom=.02)
fig.savefig(art/'cohort_design.png',dpi=360)
plt.close(fig)

r=pd.read_csv(check/'eight_cpg_mouse_counts.tsv',sep='\t')
r['beta']=100*r.methylated/r.depth
g=r.groupby(['group','gsm','age','region'],as_index=False).beta.mean()
study=['GSE80672 adult males','GSE120132 males','GSE120132 females']
titles=['Discovery males','External cohort 1 males','External cohort 1 females']
fig,axes=plt.subplots(2,3,figsize=(7.1,4.05),sharex=True,sharey=True)
for i,reg in enumerate(['Pfkfb2','Frmd5']):
 for j,(name,title,color) in enumerate(zip(study,titles,[navy,green,purple])):
  ax=axes[i,j];d=g[g.region.eq(reg)&g.group.eq(name)]
  assert len(d)==[141,16,12][j]
  ax.scatter(d.age,d.beta,s=13,alpha=.57,color=color,edgecolors='none')
  a,b=np.polyfit(d.age,d.beta,1)
  s=np.array([d.age.min(),d.age.max()]);ax.plot(s,a*s+b,lw=1.1,color=color)
  ax.set(ylim=(27,103),xlim=(0,37),xticks=[5,15,25,35],yticks=[30,50,70,90])
  ax.grid(alpha=.16,lw=.6)
  if i==0:ax.set_title(title,fontsize=9,fontweight='bold',pad=5)
  if j==0:ax.set_ylabel(rf'$\it{{{reg}}}$'+' (%)')
  if j==2:ax.annotate('n = '+str(len(d)),(.96,.13),xycoords='axes fraction',ha='right',fontsize=7.5)
fig.supxlabel('Age (months)',y=.015,fontsize=10)
fig.subplots_adjust(left=.095,right=.99,top=.93,bottom=.13,wspace=.16,hspace=.2)
fig.savefig(art/'sample_age_methylation.png',dpi=360)
plt.close(fig)

r=pd.read_csv(check/'Frmd5_old_mouse_region_means.tsv',sep='\t')
m=pd.read_csv(check/'parabiosis_public_sample_crosswalk.tsv',sep='\t')[['geo_accession','publisher_RRBS_outlier']]
r=r.merge(m,left_on='gsm',right_on='geo_accession',validate='one_to_one')
fig,axes=plt.subplots(1,2,figsize=(6.8,3.0),sharey=True)
for ax,stage,title in zip(axes,['parabiosis','recovery'],['Attached','After recovery']):
 d=r[r.stage.eq(stage)]
 for i,het in enumerate([False,True]):
  v=d[d.young_partner.eq(het)].sort_values('beta')
  assert len(v)==5
  offset=np.linspace(-.11,.11,len(v))
  flagged=v.publisher_RRBS_outlier.to_numpy()
  ax.scatter(i+offset[~flagged],v.beta[~flagged],s=29,color=[navy,green][i],zorder=2)
  ax.scatter(i+offset[flagged],v.beta[flagged],s=44,marker='x',color='#B4512F',zorder=3)
  ax.hlines(v.beta.mean(),i-.22,i+.22,color='#27303B',lw=1.1,zorder=1)
 ax.set_title(title,fontweight='bold',pad=5)
 ax.set(xticks=[0,1],xticklabels=['Old partner','Young partner'],xlim=(-.48,1.48))
 ax.grid(axis='y',alpha=.16)
axes[0].set_ylabel('Frmd5 region methylation (%)')
fig.subplots_adjust(left=.13,right=.98,top=.89,bottom=.17,wspace=.18)
fig.savefig(art/'sample_Frmd5_by_stage.png',dpi=360)
