#!/usr/bin/env python3
from pathlib import Path
import argparse, zipfile
import pandas as pd, numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
p=argparse.ArgumentParser(description='Render S7 and S8 directly from final Source Data matrices');p.add_argument('--source',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();r=a.source;o=a.out;o.mkdir(exist_ok=True,parents=True)
habs=['Carbonate','Plastic','Shark egg','ARMS','Crab','Anemone']
read=lambda n:pd.read_csv(r/'Supplementary_Figure_S8'/n,sep='\t',index_col=0).loc[habs]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','pdf.fonttype':42,'axes.labelsize':10,'xtick.labelsize':9,'ytick.labelsize':10,'legend.fontsize':9})
# Preserve original order palette where possible; assign new taxa distinct hues.
order_colors={'Methylococcales':'#237caf','Rhodobacterales':'#9ebfdd','Granulosicoccales':'#f18b26','UBA6615':'#ffbf80','Thiotrichales':'#2f9e44','UBA1135':'#9bd391','Acidimicrobiales':'#d63d42','Rhizobiales':'#f49b9d','Pseudomonadales':'#8d64ab','Kiloniellales':'#c4b2d7','Woesiales':'#93644f','Arenicellales':'#c6a99b','SZUA-229':'#df78bb','Desulfobacterales':'#f4c1d5','UWMA-0217':'#008d80','Geminicoccales':'#d5a72c','Desulfobulbales':'#6376a8','Other orders':'#bfc3c8'}
classes=[('high_confidence_producer','Very likely / likely producers','#206b91'),('possible_producer','Possible producers','#80b5d1'),('salvager','Potential cobinamide salvagers','#d8a14b'),('predicted_nonproducer','Predicted non-producers','#c8cdd3'),('archaea','Archaea (not classified)','#eeeeee')]
guilds=[('Methanotroph','Methanotrophs','#59b3a0'),('Sulfur-oxidizing autotroph','Sulfur-oxidizing autotrophs','#f08b69'),('Other autotroph','Other autotrophs','#8d9fc9'),('Other','Other community members','#c9a4cb')]
def save(f,name):
 for ext in ['png','svg','pdf']:f.savefig(o/f'{name}.{ext}',dpi=350 if ext=='png' else None,bbox_inches='tight',facecolor='white')
 plt.close(f)
def grouped(w,labels):return w.T.groupby(labels).sum().T
def share(w):return w.div(w.sum(axis=1),axis=0)*100
C=read('Fig8A_biosynthetic_classes.tsv');T2=read('Fig8B_producer_taxonomic_share.tsv');G=read('Fig8C_producer_guild_share.tsv');retain=list(T2);assert np.allclose(C.sum(axis=1),100) and np.allclose(T2.sum(axis=1),100) and np.allclose(G.sum(axis=1),100)
extra=[t for t in retain if t not in order_colors]; extra_colors=['#46687c','#a69932','#964a70','#7f9978','#a66636','#5e64a7','#7ca9ba'];order_colors.update(dict(zip(extra,extra_colors)))
fig=plt.figure(figsize=(10,10.8));gs=fig.add_gridspec(4,2,width_ratios=[3.3,1.5],height_ratios=[1,1,1,1.48],left=.19,right=.98,top=.95,bottom=.065,hspace=.65,wspace=.08)
def bars(row,dat,cols,labels,colors,title,xlabel):
 ax=fig.add_subplot(gs[row,0]);leg=fig.add_subplot(gs[row,1]);leg.axis('off');bottom=np.zeros(6)
 for k,c in zip(cols,colors):
  v=dat[k].to_numpy();ax.barh(np.arange(6),v,left=bottom,height=.76,color=c,edgecolor='white',linewidth=.35);bottom+=v
 ax.set_yticks(np.arange(6),habs);ax.invert_yaxis();ax.set_xlim(0,100);ax.set_xticks(np.arange(0,101,20));ax.set_xlabel(xlabel,labelpad=3);ax.set_title(title,loc='left',weight='bold',pad=8);ax.grid(axis='x',alpha=.15);ax.set_axisbelow(True)
 leg.legend(handles=[Patch(facecolor=c,label=l) for l,c in zip(labels,colors)],loc='center left',frameon=False,handlelength=1.25,labelspacing=.55,borderaxespad=0)
 return ax
bars(0,C,[c[0] for c in classes],[c[1] for c in classes],[c[2] for c in classes],'a  Biosynthesis and salvage potential','Habitat MAG-relative abundance (%)')
bars(1,T2,list(T2),list(T2),[order_colors.get(k,'#a3a3a3') for k in T2],'b  Taxonomic contribution of potential producers','Share of potential producer abundance (%)')
bars(2,G,[g[0] for g in guilds],[g[1] for g in guilds],[g[2] for g in guilds],'c  Ecological guild contribution of potential producers','Share of potential producer abundance (%)')
traits=[('MetH_supported','MetH'),('MetH_without_MetE','MetH without MetE'),('NrdJ_unambiguous','NrdJ'),('NrdJ_without_any_candidate_I_III_pair','NrdJ without recovered independent RNR'),('BtuB','BtuB'),('BtuM_core_residue_supported','BtuM'),('remodeling_marker','CbiZ or CbiR')]
# compute directly to include flags not in previous mapping summary
W=pd.read_csv(r/'Supplementary_Figure_S8/Fig8D_acquisition_utilization.tsv',sep='\t',index_col=0).loc[[t for t,l in traits],habs+['Overall']];ax=fig.add_subplot(gs[3,:]);im=ax.imshow(W.values,vmin=0,vmax=100,cmap='Blues',aspect='auto');ax.set_yticks(range(len(traits)),[l for t,l in traits],fontsize=9);ax.set_xticks(range(7),habs+['Overall'],rotation=25,ha='right');ax.set_title('d  Corrinoid utilization, acquisition and remodeling',loc='left',fontweight='bold',pad=8);ax.axvline(5.5,color='white',linewidth=3)
for i in range(W.shape[0]):
 for j in range(W.shape[1]):v=W.iloc[i,j];ax.text(j,i,f'{v:.1f}',ha='center',va='center',color='white' if v>=57 else '#172c3a',fontsize=9)
for spine in ax.spines.values():spine.set_visible(False)
ax.tick_params(length=0);cb=fig.colorbar(im,ax=ax,shrink=.85,pad=.02);cb.set_label('MAG-relative abundance (%)');save(fig,'Supplementary_Fig8_revised')
hs=['Carbonate','Plastic','Shark egg'];tot=pd.read_csv(r/'Supplementary_Figure_S7/Fig7_vitamin_habitat_totals.tsv',sep='\t',index_col=0);flags=tot.columns;F2=pd.read_csv(r/'Supplementary_Figure_S7/Fig7_taxonomic_shares.tsv',sep='\t',header=[0,1],index_col=0);assert np.allclose(F2.sum(),100)
fig,axs=plt.subplots(1,3,figsize=(10.3,max(5.8,.30*len(F2)+1.45)),sharey=True,layout='constrained');
for ax,h in zip(axs,hs):
 z=F2[h];im=ax.imshow(z.values,vmin=0,vmax=100,cmap='viridis',aspect='auto');ax.set_title(h+' biofilm',fontsize=11);ax.set_xticks(range(4),[f'{v}\n{tot.loc[h,v]:.1f}%' for v in flags]);ax.set_yticks(range(len(z)),z.index);ax.tick_params(length=0);ax.set_xticks(np.arange(-.5,4,1),minor=True);ax.set_yticks(np.arange(-.5,len(z),1),minor=True);ax.grid(which='minor',color='white',linewidth=.35,alpha=.4);ax.tick_params(which='minor',length=0)
 for i in range(len(z)):
  for j in range(4):
   v=z.iloc[i,j]
   if v>=2:ax.text(j,i,f'{v:.0f}',ha='center',va='center',fontsize=8,color='black' if v>=55 else 'white')
fig.colorbar(im,ax=axs,shrink=.85,pad=.025,label='Share of predicted vitamin biosynthetic capacity (%)');save(fig,'Supplementary_Fig7_revised')
