from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
root=Path(__file__).resolve().parent
read=lambda name: pd.read_csv(root/'source_data'/name,sep='\t')
groups=['Carbonate','Plastic','Shark_egg','ARMS','Crab','Anemone']
labels=['Carbonate','Plastic','Shark egg','ARMS','Crab','Anemone']
colors=dict(zip(groups,['#555555','#2676B8','#D99728','#278C6B','#9C64AC','#C95F52']))
markers=dict(zip(groups,['o','o','D','s','^','v']))
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'pdf.fonttype':42,'svg.fonttype':'none','font.family':'DejaVu Sans'})
def axes():
    fig, axs=plt.subplots(2,2,figsize=(8.8,6.6))
    fig.subplots_adjust(left=.105,right=.973,top=.94,bottom=.155,wspace=.34,hspace=.49)
    for letter,ax in zip('abcd',axs.flat):
        ax.text(-.145,1.045,letter,transform=ax.transAxes,va='bottom',fontsize=14,fontweight='bold')
        ax.grid(axis='y',color='.93',lw=.65)
        ax.set_axisbelow(True)
    return fig,axs.flat
def legend(fig, line=False):
    hs=[Line2D([],[],color=colors[g],marker=markers[g] if not line else None,linestyle='-' if line else '',markersize=5,label=l) for g,l in zip(groups,labels)]
    fig.legend(handles=hs,loc='lower center',bbox_to_anchor=(.5,.024),ncol=6,frameon=False,fontsize=9,handletextpad=.4,columnspacing=1.25)
def save(fig,name):
    for ext in ['pdf','svg','png']:
        fig.savefig(root/f'{name}.{ext}',dpi=350,bbox_inches='tight',pad_inches=.07,facecolor='white')
    plt.close(fig)
def curves(ax,d,col,xlabel,ylabel,ref):
    for _,z in d.groupby('Sample'):
        z=z.sort_values('Depth')
        ax.plot(z.Depth,z[col],color=colors[z.Substrate.iloc[0]],lw=1,alpha=.83)
    ax.axvline(ref,color='.4',ls='--',lw=.8)
    ax.set_xlabel(xlabel); ax.set_ylabel(ylabel)
    ax.set_xscale('log'); ax.set_xticks([50,100,250,500,1000,2500] if ref==1000 else [100,250,500,1000,2500,5000,10000])
    ax.set_xticklabels(['50','100','250','500','1k','2.5k'] if ref==1000 else ['100','250','500','1k','2.5k','5k','10k'],fontsize=8.5)
    ax.minorticks_off()
sm=read('singlem_rare.tsv').query('Minimum_hits==1')
rp=read('rps3_rare.tsv')
fig,(a,b,c,d)=axes()
curves(a,sm,'Median_Shannon','Read hits per marker','Median marker Shannon index',1000)
curves(b,sm,'Median_richness','Read hits per marker','Median marker-window richness',1000)
curves(c,rp,'Shannon_mean','Bacterial rpS3 read records','rpS3 Shannon index',10000)
curves(d,rp,'Richness_mean','Bacterial rpS3 read records','Detected rpS3 clusters',10000)
legend(fig,True);save(fig,'Supplementary_Fig_S10')
p=read('rps3_primary.tsv')
q=read('rps3_pcoa.tsv')
cnt=read('cluster_recovery.tsv').query('Domain=="Prokaryotes"')
fig,(a,b,c,d)=axes()
base=np.zeros(len(cnt))
for vals,lab,col in [(cnt.Direct,'Exact MAG contig','#397FA4'),(cnt.Linked-cnt.Direct,'Bin linkage only','#9CC7DA'),(cnt.OTUs-cnt.Linked,'No linkage','#D4D5D7')]:
    a.bar(range(len(cnt)),vals,bottom=base,color=col,width=.65,label=lab);base+=vals.values
a.set_xticks(range(len(cnt)),[f'{x}%' for x in cnt.AA]);a.set_xlabel('Amino acid clustering identity');a.set_ylabel('Prokaryotic rpS3 clusters')
a.legend(loc='upper center',bbox_to_anchor=(.5,-.30),frameon=False,fontsize=8,ncol=1)
for i,g in enumerate(groups):
    v=p.query('Substrate==@g').Rarefied_Shannon.to_numpy()
    b.scatter(i+np.linspace(-.11,.11,len(v)) if len(v)>1 else [i],v,color=colors[g],marker=markers[g],s=32,linewidth=.4,edgecolor='white',zorder=3)
    if len(v)>1:b.plot([i-.23,i+.23],[np.median(v)]*2,color=colors[g],lw=2,zorder=2)
    z=q.query('Substrate==@g')
    c.scatter(z.PC1,z.PC2,color=colors[g],marker=markers[g],s=44,edgecolor='white',linewidth=.5,zorder=2)
    z=p.query('Substrate==@g')
    d.scatter(z.SingleM_Shannon,z.Rarefied_Shannon,color=colors[g],marker=markers[g],s=38,edgecolor='white',linewidth=.5,zorder=2)
b.set_xticks(range(6),labels,rotation=30,ha='right',fontsize=8.5);b.set_ylabel('Rarefied rpS3 Shannon index')
c.set_xlabel('PCoA1 (17.1%)');c.set_ylabel('PCoA2 (12.8%)');c.axhline(0,color='.87',lw=.6);c.axvline(0,color='.87',lw=.6)
d.set_xlabel('SingleM median marker Shannon index');d.set_ylabel('Rarefied rpS3 Shannon index')
rho=p[['SingleM_Shannon','Rarefied_Shannon']].corr(method='spearman').iloc[0,1]
d.text(.04,.94,fr'Spearman $\rho$ = {rho:.3f}',transform=d.transAxes,va='top',fontsize=9)
# More separation between rows for a legend and substrate labels.
fig.subplots_adjust(hspace=.78,bottom=.145)
legend(fig);save(fig,'Supplementary_Fig_S11')
