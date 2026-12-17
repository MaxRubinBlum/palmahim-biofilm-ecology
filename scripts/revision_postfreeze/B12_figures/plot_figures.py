#!/usr/bin/env python3
from pathlib import Path
import argparse, zipfile
import pandas as pd, numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();r=a.root;o=a.out;o.mkdir(exist_ok=True,parents=True)
D=pd.read_csv(r/'B12_ecology_stage/MAG_B12_integrated.tsv',sep='\t').set_index('MAG').sort_index()
with zipfile.ZipFile(r/'Supplementary_Tables.zip') as z:Q=pd.read_excel(z.open('Supplementary_Table_S3_ATLAS_Summary.xlsx')).set_index('MAG').loc[D.index]
assert len(D)==565 and Q.Order.fillna('').equals(D.Order.fillna(''))
A=Q.filter(like=' relative abundance (%)').T;A.index=A.index.str.replace(' relative abundance (%)','',regex=False)
meta=pd.read_csv(r/'B12_mapping_stage/sample_habitat_metadata.tsv',sep='\t').set_index('sample');assert set(A.index)==set(meta.index)
habs=['Carbonate','Plastic','Shark egg','ARMS','Crab','Anemone']; H=A.groupby(meta.habitat).mean().loc[habs]; assert np.allclose(H.sum(axis=1),100)
S=pd.read_csv(r/'B12_mapping_stage/habitat_profiles_all_mappings.tsv',sep='\t'); M=pd.read_csv(r/'B12_mapping_stage/mapping_summary.tsv',sep='\t'); orig=S[S.mapping=='Original'].pivot(index='habitat',columns='trait',values='mean_pct').loc[habs]; assert np.allclose(H@D.producer.astype(int),orig.producer)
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
P=H.mul(D.producer.astype(int),axis=1);T=share(grouped(P,D.Order.fillna('Unresolved')));retain=T.columns[T.max()>=5].tolist();retain=sorted(retain,key=lambda x:T[x].mean(),reverse=True);T2=T[retain].copy();T2['Other orders']=T.drop(columns=retain).sum(axis=1);assert np.allclose(T2.sum(axis=1),100)
extra=[t for t in retain if t not in order_colors]; extra_colors=['#46687c','#a69932','#964a70','#7f9978','#a66636','#5e64a7','#7ca9ba'];order_colors.update(dict(zip(extra,extra_colors)))
G=share(grouped(P,D.original_guild)); G=G[[g[0] for g in guilds]]; C=orig[[c[0] for c in classes]];assert np.allclose(C.sum(axis=1),100) and np.allclose(G.sum(axis=1),100)
C.to_csv(o/'Fig8A_biosynthetic_classes.tsv',sep='\t');T2.to_csv(o/'Fig8B_producer_taxonomic_share.tsv',sep='\t');T.to_csv(o/'Fig8B_all_orders.tsv',sep='\t');G.to_csv(o/'Fig8C_producer_guild_share.tsv',sep='\t')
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
W=H@D[[t for t,l in traits]].astype(int); W.loc['Overall']=(A@D[[t for t,l in traits]].astype(int)).mean(); W=W.T;W.to_csv(o/'Fig8D_acquisition_utilization.tsv',sep='\t');ax=fig.add_subplot(gs[3,:]);im=ax.imshow(W.values,vmin=0,vmax=100,cmap='Blues',aspect='auto');ax.set_yticks(range(len(traits)),[l for t,l in traits],fontsize=9);ax.set_xticks(range(7),habs+['Overall'],rotation=25,ha='right');ax.set_title('d  Corrinoid utilization, acquisition and remodeling',loc='left',fontweight='bold',pad=8);ax.axvline(5.5,color='white',linewidth=3)
for i in range(W.shape[0]):
 for j in range(W.shape[1]):v=W.iloc[i,j];ax.text(j,i,f'{v:.1f}',ha='center',va='center',color='white' if v>=57 else '#172c3a',fontsize=9)
for spine in ax.spines.values():spine.set_visible(False)
ax.tick_params(length=0);cb=fig.colorbar(im,ax=ax,shrink=.85,pad=.02);cb.set_label('MAG-relative abundance (%)');save(fig,'Supplementary_Fig8_revised')
# Fig 7: reconstruct original module calls for other vitamins, retain original three habitat panels.
K=pd.read_excel(r/'METABOLIC_result(20261206-153118).xlsx',sheet_name='KEGGModuleHit').set_index('Module.ID');cols=[m+'.Module.presence' for m in D.index];flags=pd.DataFrame({'B12':D.producer.astype(int)},index=D.index)
for vitamin,k in [('B9','M00126'),('B1','M00127'),('B2','M00125')]:
 v=K.loc[k,cols];assert set(v.unique())<={'Present','Absent'};flags[vitamin]=(v.to_numpy()=='Present').astype(int)
flags.to_csv(o/'Fig7_MAG_vitamin_flags.tsv',sep='\t'); hs=['Carbonate','Plastic','Shark egg'];tot=H.loc[hs]@flags;tot.to_csv(o/'Fig7_vitamin_habitat_totals.tsv',sep='\t');rows=[];blocks={}
for h in hs:
 for vit in flags:
  q=H.loc[h]*flags[vit];block=q.groupby(D.Order.fillna('Unresolved')).sum()/q.sum()*100;blocks[(h,vit)]=block
F=pd.DataFrame(blocks).fillna(0); keep=F.index[F.max(axis=1)>=5].tolist();keep=sorted(keep,key=lambda k:F.loc[k].sum(),reverse=True);F2=F.loc[keep].copy();F2.loc['Other orders']=F.drop(index=keep).sum();assert np.allclose(F2.sum(),100);F2.to_csv(o/'Fig7_taxonomic_shares.tsv',sep='\t');F.to_csv(o/'Fig7_all_orders.tsv',sep='\t')
fig,axs=plt.subplots(1,3,figsize=(10.3,max(5.8,.30*len(F2)+1.45)),sharey=True,layout='constrained');
for ax,h in zip(axs,hs):
 z=F2[h];im=ax.imshow(z.values,vmin=0,vmax=100,cmap='viridis',aspect='auto');ax.set_title(h+' biofilm',fontsize=11);ax.set_xticks(range(4),[f'{v}\n{tot.loc[h,v]:.1f}%' for v in flags]);ax.set_yticks(range(len(z)),z.index);ax.tick_params(length=0);ax.set_xticks(np.arange(-.5,4,1),minor=True);ax.set_yticks(np.arange(-.5,len(z),1),minor=True);ax.grid(which='minor',color='white',linewidth=.35,alpha=.4);ax.tick_params(which='minor',length=0)
 for i in range(len(z)):
  for j in range(4):
   v=z.iloc[i,j]
   if v>=2:ax.text(j,i,f'{v:.0f}',ha='center',va='center',fontsize=8,color='black' if v>=55 else 'white')
fig.colorbar(im,ax=axs,shrink=.85,pad=.025,label='Share of predicted vitamin biosynthetic capacity (%)');save(fig,'Supplementary_Fig7_revised')
# Separate sensitivity figure, all variants.
styles={'Original':('#172b3b','D'),'MAG-only':('#168075','o'),'Competitive MAPQ0':('#6689ac','s'),'Competitive MAPQ20':('#c77937','^')}
def cat(n):return 'Original' if n=='Original' else 'MAG-only' if n.startswith('MAG_only') else 'Competitive MAPQ0' if n.endswith('Q0') else 'Competitive MAPQ20'
fig,(ax,bx)=plt.subplots(1,2,figsize=(11,4.2),layout='constrained',gridspec_kw={'width_ratios':[1.3,1]});trs=[('any_unambiguous_dependent_marker','MetH or NrdJ'),('either_dependent_without_any_candidate_alternative','Dependent; no recovered alternative'),('bacterial_nonproducer_without_any_candidate_alternative','Non-producer; no recovered alternative'),('any_marker_core_BtuM','Acquisition markers'),('producer','Potential producers'),('BtuM_core_residue_supported','BtuM'),('salvager','Potential salvagers'),('high_confidence_producer','Higher-confidence producers')]
for y,(tr,label) in enumerate(trs):
 v=M[M.trait==tr];z=v[v.mapping!='Original'].mean_pct;ax.hlines(y,z.min(),z.max(),color='#c8cdd3',lw=2)
 for _,q in v.iterrows():c,m=styles[cat(q.mapping)];ax.scatter(q.mean_pct,y,c=c,marker=m,s=40 if q.mapping=='Original' else 24,zorder=5 if q.mapping=='Original' else 3,edgecolor='white',linewidth=.4)
ax.set_yticks(range(len(trs)),[l for t,l in trs]);ax.invert_yaxis();ax.set_xlim(0,100);ax.set_xlabel('Mean MAG-relative abundance (%)');ax.set_title('a  Overall capacity estimates',loc='left',weight='bold');ax.grid(axis='x',alpha=.2)
for y,h in enumerate(habs):
 for _,q in S[(S.habitat==h)&(S.trait=='producer')].iterrows():c,m=styles[cat(q.mapping)];bx.scatter(q.mean_pct,y,c=c,marker=m,s=40 if q.mapping=='Original' else 24,zorder=5 if q.mapping=='Original' else 3,edgecolor='white',linewidth=.4)
bx.set_yticks(range(6),habs);bx.invert_yaxis();bx.set_xlim(0,100);bx.set_xlabel('Potential producer abundance (%)');bx.set_title('b  Producer estimates by habitat',loc='left',weight='bold');bx.grid(axis='x',alpha=.2);bx.legend(handles=[Line2D([0],[0],marker=m,color=c,ls='None',label=l,markersize=6) for l,(c,m) in styles.items()],loc='lower right',frameon=False,fontsize=8);save(fig,'B12_mapping_sensitivity')
print('Fig8 retained orders:',retain);print('Fig7 totals:\n',tot.round(2));print('Fig8A:\n',C.round(2));print('Fig8B:\n',T2.round(2))
