from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import pandas as pd
import numpy as np
p=Path(__file__).resolve().parent
d=p/'results'
r=pd.read_csv(d/'common_scale_regional_and_CpG_effects.tsv',sep='\t')
v=pd.read_csv(d/'parabiosis_outliers_and_CpG_sensitivity.tsv',sep='\t')
colors=['#426888','#BF6925','#9057A0','#168374']
groups=[('GSE80672 adult males','age series'),('GSE120132 males','age series'),('GSE120132 females','age series'),('GSE224442','stages combined')]
labels=['GSE80672, males','GSE120132, males','GSE120132, females','GSE224442, combined','GSE224442, attached','GSE224442, recovery']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False})
def error(ax,x,lo,hi,y,color,marker='o'):
    ax.errorbar(x,y,xerr=[[x-lo],[hi-x]],fmt=marker,color=color,markersize=5.5,capsize=3,linewidth=1.4)
def style(ax,lim,xlabel):
    ax.axvline(0,color='#6E7781',lw=1,ls='--',zorder=0)
    ax.set_xlim(lim)
    ax.set_xlabel(xlabel)
    ax.grid(axis='x',alpha=.18)
    ax.tick_params(axis='y',length=0)
def note(fig,text):
    fig.text(.04,.035,text,ha='left',va='bottom',fontsize=9,color='#263645')
def save(fig,name,pdf):
    fig.savefig(d/(name+'.png'),dpi=210,facecolor='white')
    pdf.savefig(fig,facecolor='white')
    plt.close(fig)
with PdfPages(p.parent/'Mouse_Blood_Methylation_Figures.pdf') as pdf:
    fig,axs=plt.subplots(1,2,figsize=(11,5),sharey=True)
    fig.subplots_adjust(left=.24,right=.96,bottom=.24,top=.82,wspace=.13)
    fig.suptitle('Regional methylation declines across three mouse blood cohorts',fontsize=17,fontweight='bold',y=.95)
    for ax,reg in zip(axs,['Pfkfb2','Frmd5']):
        ax.set_title(reg, fontstyle='italic',pad=12)
        a=r[(r.region==reg)&(r.outcome=='regional')].set_index(['cohort','stage'])
        for i,key in enumerate(groups+[('GSE224442','parabiosis'),('GSE224442','recovery')]):
            q=a.loc[key]
            error(ax,q.effect_pp_per_10months,q.CI_low,q.CI_high,5-i,colors[min(i,3)],'o' if i<4 else 'D')
        ax.set_yticks(np.arange(5,-1,-1),labels)
        ax.set_ylim(-.7,5.7)
        style(ax,(-22,4),'Methylation change (pp per 10 months)')
    note(fig,'Points and bars show estimates and HC3 95% confidence intervals. GSE224442 old–young differences were scaled\nfrom the 18-month GEO age gap. The panels show cohort-specific contrasts without a pooled meta-analysis.')
    save(fig,'regional_age_forest',pdf)
    fig,axs=plt.subplots(1,2,figsize=(11,5.6))
    fig.subplots_adjust(left=.13,right=.96,bottom=.25,top=.82,wspace=.35)
    fig.suptitle('Age effects at the eight frozen CpGs',fontsize=17,fontweight='bold',y=.95)
    handles=[]
    for ax,region,chrom in zip(axs,['Pfkfb2','Frmd5'],['chr1','chr2']):
        ax.set_title(region, fontstyle='italic',pad=12)
        v0=r[(r.region==region)&(r.outcome=='CpG')]
        sites=sorted(v0.site.astype(int).unique())
        for i,key in enumerate(groups):
            z=v0[v0.cohort.eq(key[0])&v0.stage.eq(key[1])].set_index('site')
            for j,k in enumerate(sites):
                q=z.loc[str(k)]
                error(ax,q.effect_pp_per_10months,q.CI_low,q.CI_high,len(sites)-j-1+(.17*(i-1.5)),colors[i],['o','s','^','D'][i])
        ax.set_yticks(np.arange(len(sites)-1,-1,-1),[f'{k:,}' for k in sites])
        ax.set_ylabel(f'{chrom} CpG-C coordinate (mm10)')
        ax.set_ylim(-.58,len(sites)-.42)
        style(ax,(-29,14),'Methylation change (pp per 10 months)')
    for i in range(4):
        handles.append(plt.Line2D([0],[0],marker=['o','s','^','D'][i],color=colors[i],lw=1.5,markersize=5,label=labels[i]))
    fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,.105),ncol=4,frameon=False,fontsize=9.5)
    note(fig,'Points and bars show estimates and HC3 95% confidence intervals. Each regional direction also held after\nomitting any one CpG. Leave-one-CpG-out estimates are included in the companion tables.')
    save(fig,'per_CpG_age_forest',pdf)
    fig,ax=plt.subplots(figsize=(9.4,5.2))
    fig.subplots_adjust(left=.27,right=.93,bottom=.26,top=.83)
    fig.suptitle('Frmd5 methylation after exposure to young circulation',fontsize=16,fontweight='bold',y=.95)
    sel=v[v.region.eq('Frmd5')&v.comparison.eq('old_heterochronic')&v.outcome.eq('region')].set_index(['exclude_publisher_outliers','stage'])
    for k,stage in enumerate(['parabiosis','recovery','combined']):
        for j,excluded in enumerate([False,True]):
            q=sel.loc[excluded,stage]
            error(ax,q.effect_pp,q.CI_low,q.CI_high,2-k+(.12 if j==0 else -.12),colors[0] if j==0 else colors[1],'o' if j==0 else 'D')
    ax.set_yticks([2,1,0],['Attached', 'After recovery','Stages combined'])
    ax.set_ylim(-.45,2.45)
    style(ax,(-26,49),'Old heterochronic minus old isochronic (percentage points)')
    fig.legend(handles=[plt.Line2D([0],[0],marker='o',color=colors[0],label='All RRBS samples'),
                        plt.Line2D([0],[0],marker='D',color=colors[1],label='Excluding two author-flagged samples')],
               loc='lower center',bbox_to_anchor=(.53,.11),ncol=2,frameon=False,fontsize=10)
    note(fig,'Mouse-level contrasts adjust for sequencing lane within stage. Bars are HC3 95% confidence intervals.\nThe lane-blocked permutation tests and hypothetical pair-assignment sensitivity are tabulated separately.')
    save(fig,'Frmd5_parabiosis_stage_forest',pdf)
