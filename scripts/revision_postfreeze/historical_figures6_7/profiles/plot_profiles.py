from pathlib import Path
import argparse, zipfile, tarfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
P=Path(__file__).resolve().parent
ap=argparse.ArgumentParser(); ap.add_argument('--previous',type=Path,default=P.parent/'Palmahim_Figures6_7_revision/source_data');ap.add_argument('--stage4b',type=Path,default=P.parent/'RNA_stage4b_strand2_results.zip');ap.add_argument('--traits',type=Path,default=P.parent/'Metabolic_traits_final_checkpoint.tar(1).gz');a=ap.parse_args()
m=pd.read_csv(a.previous/'all_MAG_expression.tsv',sep='\t').set_index('MAG');d=pd.read_csv(a.previous/'all_MAG_trait_expression.tsv.gz',sep='\t').set_index(['MAG','sample','trait']);members=pd.read_csv(a.previous/'trait_membership.tsv.gz',sep='\t')
with tarfile.open(a.traits) as t:
    f=next(x for x in t.getmembers() if x.name.endswith('/MAG_ecological_traits_compact.tsv'));g=pd.read_csv(t.extractfile(f),sep='\t').set_index('MAG')
with zipfile.ZipFile(a.stage4b) as z:
    c=pd.read_csv(z.open('results/CBB_core_detection.tsv'),sep='\t'); mod=pd.read_csv(z.open('results/reviewed_module_detection.tsv'),sep='\t')
c=c[(c.tier=='strict')&(c.min_fragments==5)&c.evaluable];cbb=set(zip(c.MAG,c['sample'])); cbb_co=set(zip(c.loc[c.CBB_core_codetected,'MAG'],c.loc[c.CBB_core_codetected,'sample']))
assert len(m)==565 and set(m.index)==set(g.index)
co={}
for label,axis,tier in [('DsrAB','DsrAB_oxidative','phylogeny_supported'),('SoeABC','SoeABC_cluster','strict')]:
    x=mod[(mod.axis==axis)&(mod.tier==tier)&(mod.min_fragments==5)&mod.module_codetected];co[label]=set(zip(x.MAG,x['sample']))
co['CBB core']=cbb_co
spec=[('MMO',['Complete MMO clusters','PmoA only'],'#286c9d'),('MDH',['MDH (complete)','MDH (partial)'],'#286c9d'),('FDH',['FDH'],'#286c9d'),('DsrAB',['Oxidative-family DsrAB'],'#cf832d'),('SoeABC',['SoeABC'],'#cf832d'),('CBB core',['RuBisCO I/II','PRK'],'#458747'),('Corrin\nring',['Corrin ring biosynthesis'],'#9565a6'),('BtuB',['BtuB'],'#9565a6'),('BtuM*',['BtuM candidates'],'#9565a6'),('MetH',['MetH'],'#9565a6'),('GH/PL',['Extracellular GH/PL'],'#437e77'),('Peptidase',['Extracellular peptidases'],'#437e77'),('T4aP',['T4aP'],'#666b73'),('Tad',['Tad'],'#666b73'),('T2SS',['T2SS'],'#666b73'),('T6SS',['T6SS'],'#666b73')]
for _,ts,_ in spec:
    sub=members[members.trait.isin(ts)];assert not sub.gene.duplicated().any(),ts
roles=[('Complete canonical MMO','#286c9d'),('Canonical MMO alpha only','#83afd0'),('Sulfur oxidation + C fixation','#ae4b3c'),('Sulfur oxidation, no core C fixation','#d48932'),('Other core C fixation','#559365'),('Other','#858585')]
rolecolors=dict(roles)
def role(mag):
    r=g.loc[mag]
    if r.Canonical_MMO_cluster:return roles[0][0]
    if r.Canonical_MMO_alpha:return roles[1][0]
    if r.Sulfur_oxidation_multicomponent_proxy:return roles[2 if r.Inorganic_carbon_fixation_core_proxy else 3][0]
    if r.Inorganic_carbon_fixation_core_proxy:return roles[4][0]
    return roles[5][0]
def short_tax(mag):
    r=m.loc[mag];return r.genus if r.genus=='QPIN01' else r.order

def data_for(mags,samples):
    rows=[]
    for mag in mags:
        for s in samples:
            for lab,ts,col in spec:
                z=pd.DataFrame([d.loc[(mag,s,t)] for t in ts])
                n=int(z.target_CDS.sum());p=float(z.TPM_ge5.sum());k=int(z.CDS_ge5.sum());total=m.loc[mag,s+'_MAG_TPM']; lower=len(ts)==2 and lab in ('MMO','MDH') and z.iloc[0].target_CDS==0 and z.iloc[1].target_CDS>0
                eligible=n>0 if lab!='CBB core' else (mag,s) in cbb
                rows.append(dict(MAG=mag,sample=s,trait=lab.replace('\n',' '),target_CDS=n,CDS_ge5=k,TPM_ge5=p,MAG_TPM=total,within_MAG_pct_ge5=p/total*100 if total else np.nan,eligible=eligible,lower_tier=lower,co_detected=(mag,s) in co.get(lab,set()),role=role(mag),MAG_share_pct=total/1e4))
    return pd.DataFrame(rows)

plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'svg.fonttype':'none'})
# Explicit discrete size classes, common across both figures.
sizes=[9,19,35,60,96]
def size(v): return sizes[np.searchsorted([.01,.1,1,5],v,side='right')]

def draw(num,samples,extras):
    shares=m[[s+'_MAG_TPM' for s in samples]]/1e4; primary=shares[shares.max(axis=1)>=1].index.tolist(); primary=sorted(primary,key=lambda k:shares.loc[k].mean(),reverse=True); extra=[k for k in extras if k not in primary]; mags=primary+extra
    data=data_for(mags,samples);data.to_csv(P/f'Figure_{num}_profile_data.tsv',sep='\t',index=False)
    s_count=len(samples); block=1.52 if s_count==2 else 1.0; n=len(mags); height=max(6.2,n*(.43 if s_count==2 else .35)+2.8)
    fig=plt.figure(figsize=(13.6,height));gs=fig.add_gridspec(1,2,width_ratios=[3.0,8.2],left=.19,right=.98,top=.82,bottom=.29,wspace=.13);ax=fig.add_subplot(gs[0]);bx=fig.add_subplot(gs[1],sharey=ax)
    labels=[]; ys=[]
    for i,mag in enumerate(mags):
        mid=i*block; ys.append(mid);labels.append(mag+(' †' if mag in extra else '')+'\n'+short_tax(mag))
        if i%2==0:
            for aa in [ax,bx]:aa.axhspan(mid-block/2,mid+block/2,color='#f3f3f3',zorder=0)
        if i==len(primary) and extra:
            for aa in [ax,bx]:aa.axhline(mid-block/2,color='.65',lw=.8,ls='--')
        for j,s in enumerate(samples):
            y=mid+([-0.34,.34][j] if s_count==2 else 0); v=shares.loc[mag,s+'_MAG_TPM']; col=rolecolors[role(mag)]; ax.barh(y,v,height=.49 if s_count==2 else .57,color=col,alpha=1,edgecolor='none',zorder=3)
            txt=f'{v:.1f}' if v>=1 else (f'{v:.2f}' if v>=.01 else ('<0.01' if v>0 else '0'))
            ax.text(v+(.7 if num==6 else .35),y,txt,ha='left',va='center',fontsize=7.7,zorder=4)
            if s_count==2:ax.text(-.025,y,s,transform=ax.get_yaxis_transform(),ha='right',va='center',fontsize=6.7,color='.35')
            for k,(lab,_,color) in enumerate(spec):
                r=data[(data.MAG==mag)&(data['sample']==s)&(data.trait==lab.replace('\n',' '))].iloc[0]
                if not r.eligible:continue
                marker='^' if r.lower_tier else 'o'
                if r.CDS_ge5>0 and r.MAG_TPM>0:
                    bx.scatter(k,y,s=size(r.within_MAG_pct_ge5),marker=marker,facecolor=color,edgecolor='#202020' if r.co_detected else 'none',linewidth=1.1 if r.co_detected else 0,zorder=4)
                else:bx.scatter(k,y,s=13,marker=marker,facecolor='white',edgecolor='.55',linewidth=.8,zorder=3)
    ax.set_ylim(n*block-block/2,-block/2);ax.set_xlim(0,84 if num==6 else 35);ax.set_xticks([0,20,40,60,80] if num==6 else [0,10,20,30]);ax.set_yticks([]);ax.grid(axis='x',color='.87',lw=.6);ax.set_axisbelow(True)
    ax.set_xlabel('Share of MAG-assigned TPM (%)',fontsize=9,labelpad=7)
    for y,lab in zip(ys,labels):ax.text(-.17 if s_count==2 else -.035,y,lab,transform=ax.get_yaxis_transform(),ha='right',va='center',fontsize=8.1,linespacing=1.15)
    for sp in ['top','right','left']:ax.spines[sp].set_visible(False)
    bx.set_xlim(-.65,len(spec)-.35);bx.set_yticks([]);bx.set_xticks(range(len(spec)),[{'SoeABC':'SoeABC','CBB core':'CBB\ncore','Peptidase':'Pepti-\ndase'}.get(x[0],x[0]) for x in spec],fontsize=7.9);bx.xaxis.tick_top();bx.tick_params(length=0,pad=5)
    for sp in bx.spines.values():sp.set_visible(False)
    for sep in [2.5,4.5,5.5,9.5,11.5]:bx.axvline(sep,color='.83',lw=.7)
    for l,r,txt in [(0,2,'C1 oxidation'),(3,4,'Sulfur'),(5,5,'Carbon'),(6,9,'Corrinoids'),(10,11,'Extracellular'),(12,15,'Attachment / secretion')]:
        bx.text((l+r)/2,1.105,txt,transform=bx.get_xaxis_transform(),ha='center',va='bottom',fontsize=8.6,fontweight='bold')
    ax.text(0,1.17,'a  Transcript abundance',transform=ax.transAxes,fontsize=11,fontweight='bold');bx.text(0,1.17,'b  Functional transcription profiles',transform=bx.transAxes,fontsize=11,fontweight='bold')
    # Compact legends in dedicated space below plots.
    role_handles=[Patch(facecolor=color,label=lab) for lab,color in roles]
    fig.legend(handles=role_handles,loc='lower left',bbox_to_anchor=(.16,.135),ncol=3,frameon=False,fontsize=8,handlelength=1.3,columnspacing=1.15,title='Genomic display role (hierarchical)',title_fontsize=8.2)
    size_handles=[Line2D([0],[0],marker='o',color='none',markerfacecolor='.35',markeredgecolor='none',markersize=np.sqrt(sz),label=lab) for sz,lab in zip(sizes,['<0.01%','0.01–<0.1%','0.1–<1%','1–<5%','≥5%'])]
    fig.legend(handles=size_handles,loc='lower left',bbox_to_anchor=(.16,.028),ncol=5,frameon=False,fontsize=8,handletextpad=.3,columnspacing=.9,title='Filled dots: within-MAG TPM (CDS ≥5 fragments)',title_fontsize=8.2)
    status=[Line2D([0],[0],marker='o',color='none',markeredgecolor='.55',markerfacecolor='white',markersize=4,label='Recovered, below threshold'),Line2D([0],[0],marker='o',color='none',markeredgecolor='#222222',markerfacecolor='#cf832d',markersize=6,label='Diagnostic components co-detected'),Line2D([0],[0],marker='^',color='none',markeredgecolor='none',markerfacecolor='#286c9d',markersize=6,label='Lower-tier MMO / MDH evidence')]
    fig.legend(handles=status,loc='lower right',bbox_to_anchor=(.98,.03),ncol=1,frameon=False,fontsize=8,handletextpad=.5)
    fig.text(.16,.008,'Blank = no curated target (CBB: no evaluable strict core).  † Additional illustrative population.  * BtuM candidate.',fontsize=7.7,color='.25')
    if s_count==2:fig.text(.19,.88,'Paired rows: PT9 (upper), PT10 (lower)',fontsize=8.5,color='.3')
    for ext in ['png','svg','pdf']:fig.savefig(P/f'Figure_{num}_profiles.{ext}',dpi=350,bbox_inches='tight',pad_inches=.12,facecolor='white')
    plt.close(fig)
    print(num, 'primary',primary,'additional',extra, 'displayed shares',shares.loc[mags].sum().to_dict())
draw(6,['PT9','PT10'],['MAG400','MAG404']);draw(7,['PM39'],['MAG116'])
