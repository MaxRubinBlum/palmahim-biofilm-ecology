from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

root=Path(__file__).resolve().parent
s=root/'source_data'
read=lambda name: pd.read_csv(s/name,sep='\t')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'pdf.fonttype':42,'svg.fonttype':'none','savefig.facecolor':'white'})
A=read('MAG_order_abundance_original_display.tsv').set_index('Order')
samples=list(A.columns)
meta=read('sample_metadata.tsv').set_index('Sample').loc[samples,'Substrate']
groups=['Carbonate','Plastic','Shark_egg','ARMS','Crab','Anemone']
labels=['Carbonate','Plastic','Shark egg','ARMS','Crab','Anemone']
# Same habitat colors throughout this package, following the original Fig. 2.
colors=dict(zip(groups,['#555555','#2676B8','#D99728','#278C6B','#9C64AC','#C95F52']))
markers=dict(zip(groups,['o','o','D','s','^','v']))
xs=np.arange(len(samples))
starts=[np.flatnonzero(meta.values==g)[0] for g in groups]
ends=[np.flatnonzero(meta.values==g)[-1] for g in groups]

def markpanel(ax,letter,title):
    ax.set_title(title,loc='left',fontsize=10.5,fontweight='semibold',pad=10)
    ax.text(-.055,1.045,letter,transform=ax.transAxes,fontsize=12,fontweight='bold',ha='right',va='bottom')

def sampleaxis(ax):
    ax.set_xlim(-.55,len(samples)-.45);ax.set_xticks(xs,samples,rotation=55,ha='right',fontsize=7.5)
    for k in ends[:-1]:ax.axvline(k+.5,color='.90',lw=.7,zorder=0)

def save(fig,name):
    for ext in ['pdf','svg','png']:
        fig.savefig(root/f'{name}.{ext}',dpi=400,bbox_inches='tight',pad_inches=.09)
    plt.close(fig)

# Supplement: independent representation diagnostics, not total DNA recruitment.
fig,axes=plt.subplots(2,2,figsize=(11.5,7.4),gridspec_kw={'width_ratios':[1.4,1]})
fig.subplots_adjust(left=.09,right=.98,bottom=.13,top=.93,hspace=.65,wspace=.37)
a,b,c,d=axes.flat
ex=read('sample_recovery_exact.tsv').query('domain=="d__Bacteria"').set_index('sample').loc[samples]
im=read('sample_recovery_imperfect.tsv').query('domain=="d__Bacteria"').set_index('sample').loc[samples]
assert np.allclose(ex[['MAG_linked','Assembled_only','Unaccounted']].sum(axis=1),100)
markpanel(a,'a','SingleM bacterial marker recovery')
base=np.zeros(len(samples))
for col,lab,color in [('MAG_linked','MAG-linked','#397FA4'),('Assembled_only','Assembly only','#9CC7DA'),('Unaccounted','Unaccounted','#E2E3E5')]:
    a.bar(xs,ex[col],bottom=base,width=.78,color=color,label=lab,zorder=2);base+=ex[col].values
# Overlay imperfect MAG-linked estimate as open point.
a.scatter(xs,im.MAG_linked,s=17,facecolors='white',edgecolors='#172E42',linewidth=.75,label='MAG-linked (imperfect)',zorder=4)
a.set_ylim(0,103);a.set_ylabel('Mean marker abundance (%)');sampleaxis(a)
a.legend(loc='upper left',bbox_to_anchor=(0,-.26),ncol=2,frameon=False,fontsize=7.5,columnspacing=.8,handletextpad=.4)

markpanel(b,'b','Taxonomic profile agreement')
pdiss=read('profile_dissimilarity.tsv'); rank_order=['phylum','order','genus']
for i,rank in enumerate(rank_order):
    for j,(profile,lab,col) in enumerate([('SingleM_all','All SingleM vs MAGs','#316D95'),('SingleM_MAG_linked','MAG-linked SingleM vs MAGs','#C87838')]):
        v=pdiss.query('Rank==@rank and Profile_A==@profile and Profile_B=="Original_MAGs"').Bray_Curtis.to_numpy();assert len(v)==19
        x=i+(j-.5)*.32;b.scatter(x+np.linspace(-.06,.06,len(v)),v,s=13,color=col,alpha=.7,label=lab if i==0 else None,zorder=3);b.plot([x-.105,x+.105],[np.median(v)]*2,color=col,lw=2,zorder=4)
b.set_xticks(range(3),['Phylum','Order','Genus']);b.set_ylim(0,1);b.set_ylabel('Bray–Curtis dissimilarity');b.grid(axis='y',color='.92',lw=.6);b.set_axisbelow(True);b.legend(loc='upper left',bbox_to_anchor=(0,-.20),frameon=False,fontsize=7.7)

markpanel(c,'c','rpS3 marker representation')
r=read('rpS3_primary_results.tsv').set_index('Sample').loc[samples];assert (r.AA_identity==99).all() and (r.NT_identity==97).all()
for g in groups:
    idx=np.flatnonzero(meta.values==g);z=r.iloc[idx];v=z.MAG_linked_fractional_abundance_pct.to_numpy();lo=z.MAG_linked_lower_bound_pct.to_numpy();hi=z.MAG_linked_upper_bound_pct.to_numpy();c.scatter(idx,v,marker=markers[g],color=colors[g],s=22,zorder=3)
c.set_ylim(0,103);c.set_ylabel('MAG-linked rpS3 fraction (%)');sampleaxis(c);c.grid(axis='y',color='.92',lw=.6);c.set_axisbelow(True)

markpanel(d,'d','MAG124: alternative abundance estimates')
u=read('UWMA0217_abundance_diagnostic.tsv'); exu=u.query('Mode=="exact"').set_index('Sample').loc[['EGGPM35','EGGPM36']]; imu=u.query('Mode=="imperfect"').set_index('Sample').loc[['EGGPM35','EGGPM36']]
# Original bacterial MAG normalization, all markers, and marker-linked subset are deliberately separated.
series=[(exu.Original_MAG124_pct,'Original MAGs','#555555'),(exu.MAG124_possible_all_pct,'Exact / all markers','#9CC7DA'),(imu.MAG124_possible_all_pct,'Imperfect / all markers','#397FA4'),(exu.MAG124_possible_linked_pct,'Exact / MAG-linked','#F3C891'),(imu.MAG124_possible_linked_pct,'Imperfect / MAG-linked','#C87838')]
for j,(v,lab,color) in enumerate(series):d.bar(np.arange(2)+(j-2)*.15,v,width=.137,color=color,label=lab)
d.set_xticks(range(2),['EGGPM35','EGGPM36']);d.set_ylim(0,70);d.set_ylabel('MAG124-associated abundance (%)');d.grid(axis='y',color='.92',lw=.6);d.set_axisbelow(True);d.legend(loc='upper left',bbox_to_anchor=(0,-.18),ncol=2,frameon=False,fontsize=7.2,columnspacing=.8,handletextpad=.35)
save(fig,'Supplementary_Fig_S9')
