#!/usr/bin/env python3
"""Plot C1/sulfur RNA profiles using mean transcription per curated CDS."""
from pathlib import Path
import argparse, io, hashlib, zipfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.colors import to_rgb
P=Path(__file__).resolve().parent
S=['PT9','PT10','PM39']
sha=lambda b:hashlib.sha256(b).hexdigest()
# Keep the previous population selection and DNA/role assignments; use frozen RNA totals.
# Plot data can also be reproduced without archives by running --plot-only.
traits=[('PmoA','PmoA'),('PmoB','PmoB'),('PmoC','PmoC'),('XoxF5','XoxF5'),('MxaF','MxaF'),('FDH_soluble','FDH\nsol.'),('FDH_respiratory','FDH\nresp.'),('SQR','SQR'),('FccAB','FccAB'),('DsrAB','DsrAB'),('SoeABC','SoeABC'),('Sox','Sox'),('RuBisCO_I','RuBisCO\nI'),('RuBisCO_II','RuBisCO\nII'),('PRK','PRK'),('CoxA','CoxA'),('Cbb3','cbb₃'),('Bd','bd'),('NarG','NarG'),('Nap','NapA'),('Nir','NirK/S'),('Nor','NorB'),('Nos','NosZ')]
groups=[('Methane oxidation',0,2,'#2f6b99'),('Methanol',3,4,'#2f6b99'),('Formate',5,6,'#2f6b99'),('Sulfur oxidation',7,11,'#be782b'),('Carbon fixation',12,14,'#745399'),('O₂ respiration',15,17,'#39856d'),('N oxide reduction',18,22,'#9d5361')]
colors={traits[j][0]:col for _,lo,hi,col in groups for j in range(lo,hi+1)}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'svg.fonttype':'none'})
roles={'Canonical MMO cluster':'#306e98','Canonical MMO α only':'#83a9c6','Sulfur + C-fixation potential':'#a96624','Sulfur; C-fixation unresolved':'#d69b52','Other C-fixation potential':'#745399','Other':'#818181'}
labels={'Canonical MMO cluster':'Canonical methanotroph','Canonical MMO α only':'Candidate methanotroph','Sulfur + C-fixation potential':'Sulfur oxidizer\nC-fixation potential','Sulfur; C-fixation unresolved':'Sulfur oxidizer\nC-fixation unresolved','Other C-fixation potential':'C-fixation potential','Other':'Other'}
def pale(c):return tuple(.38*x+.62 for x in to_rgb(c))
def size(v):return 2.8+1.85*(np.log10(max(v,.001))+3)
def pct(v):return f'{v:.1f}%' if v>=1 else f'{v:.2f}%' if v>=.01 else '<0.01%' if v>0 else '0%'
def dna(v):return pct(v).rstrip('%')
def draw(n):
    d=pd.read_csv(P/f'Figure_{n}_population_data.tsv',sep='\t');q=pd.read_csv(P/f'Figure_{n}_functional_data.tsv',sep='\t').set_index(['MAG','sample','trait']);mags=d.MAG.drop_duplicates().tolist();samples=d['sample'].drop_duplicates().tolist();egg=n==6;N=len(mags)
    # Physical row heights keep paired library symbols distinct; identical dot sizes in both figures.
    row_height=4.62 if egg else 3.9345
    top_margin=.85; bottom_margin=1.02
    h=row_height+top_margin+bottom_margin
    fig=plt.figure(figsize=(18.2,h),facecolor='white')
    gs=fig.add_gridspec(1,2,left=.115,right=.985,top=1-top_margin/h,bottom=bottom_margin/h,wspace=.07,width_ratios=[2.55,13.65]);ax=fig.add_subplot(gs[0]);bx=fig.add_subplot(gs[1],sharey=ax)
    for i,mag in enumerate(mags):
        z=d[d.MAG==mag].set_index('sample').loc[samples];r=z.iloc[0];col='#555555'
        if i%2==0:bx.axhspan(i-.5,i+.5,color='#f4f4f4',zorder=0)
        if i and r.illustrative and not d[d.MAG==mags[i-1]].iloc[0].illustrative:
            for a in [ax,bx]:a.axhline(i-.5,color='.65',lw=.65,ls=(0,(3,3)))
        ax.text(-.04,i,mag+('†' if r.illustrative else '')+'\n'+r.taxon,transform=ax.get_yaxis_transform(),ha='right',va='center',fontsize=9,linespacing=1.08)
        for j,s in enumerate(samples):
            v=z.loc[s,'RNA_pct'];y=i+([-0.22,.22][j] if egg else 0)
            ax.barh(y,v,height=.30 if egg else .50,color=col if j==0 else pale(col),edgecolor=col if j else 'none',linewidth=.55 if j else 0,zorder=3)
            ax.text(v+(.9 if egg else .37),y,pct(v),ha='left',va='center',fontsize=7.8 if egg else 8.5,zorder=4)
            bx.text(0,y,dna(z.loc[s,'DNA_pct']),ha='center',va='center',fontsize=7.7,color='#555555')
            for x,(k,lab) in enumerate(traits,1):
                b=q.loc[(mag,s,k)];
                if not b.target_CDS:continue
                shape='o'
                val=b.mean_within_MAG_pct_per_CDS_ge5
                if pd.notna(val) and val>0:
                    bx.plot(x,y,marker=shape,ls='none',ms=size(val),mfc=colors[k],mec='none',zorder=4)
                else:bx.plot(x,y,marker=shape,ls='none',ms=4.3,mfc='none',mec='#9b9b9b',mew=.75,zorder=4)
        bx.text(23.65,i,labels[r.role],ha='left',va='center',fontsize=8.4,linespacing=1.05)
    ax.set_ylim(N-.5,-.5);ax.set_xlim(0,85 if egg else 35);ax.set_xticks([0,20,40,60,80] if egg else [0,10,20,30]);ax.set_yticks([]);ax.set_axisbelow(True);ax.grid(axis='x',color='#e4e4e4',lw=.7);ax.tick_params(axis='x',labelsize=8.5,length=3)
    ax.set_xlabel('MAG-assigned TPM (%)',fontsize=9,labelpad=7)
    for sp in ['top','left','right']:ax.spines[sp].set_visible(False)
    ax.spines['bottom'].set_color('#666666')
    bx.set_xlim(-.65,28.25);bx.set_yticks([]);bx.set_xticks(range(len(traits)+1),['DNA\n(%)']+[x[1] for x in traits],fontsize=7.6);bx.xaxis.tick_top();bx.tick_params(length=0,pad=5)
    for j in [13,14]:bx.get_xticklabels()[j].set_fontsize(6.3)
    for sp in bx.spines.values():sp.set_visible(False)
    for lab,lo,hi,col in groups:
        l=lo+1;r=hi+1;bx.text((l+r)/2,1+.47/row_height,lab,transform=bx.get_xaxis_transform(),ha='center',va='bottom',fontsize=8.4,color=col,fontweight='medium',linespacing=1.0)
        bx.plot([l-.36,r+.36],[1+.43/row_height]*2,transform=bx.get_xaxis_transform(),color=col,lw=.9,clip_on=False)
    bx.text(23.65,1.014,'Inferred strategy',transform=bx.get_xaxis_transform(),ha='left',va='bottom',fontsize=8.5)
    ax.text(0,1+.64/row_height,'a',transform=ax.transAxes,fontsize=11,fontweight='bold')
    bx.text(0,1+.64/row_height,'b',transform=bx.transAxes,fontsize=11,fontweight='bold')
    hs=[Line2D([],[],marker='o',ls='none',mfc='#555555',mec='none',ms=size(v),label=l) for v,l in zip([.001,.01,.1,1,10],['≤0.001','0.01','0.1','1','10'])]
    fig.legend(handles=hs,title='Mean CDS TPM (% of MAG TPM)',loc='lower left',bbox_to_anchor=(bx.get_position().x0,.035),ncol=5,frameon=False,fontsize=8.4,title_fontsize=8.7,handletextpad=.3,columnspacing=.8)
    if egg:fig.legend(handles=[Patch(facecolor='#555555',label='PT9'),Patch(facecolor=pale('#555555'),edgecolor='#555555',label='PT10')],loc='lower left',bbox_to_anchor=(.115,.035),ncol=2,frameon=False,fontsize=8.2,handlelength=1.6,columnspacing=.8)
    for ext in ['pdf','svg','png']:fig.savefig(P/f'Figure_{n}_Nar_reconciled.{ext}',dpi=350,facecolor='white',bbox_inches='tight',pad_inches=.12)
    plt.close(fig)
for n in [6,7]:draw(n)
