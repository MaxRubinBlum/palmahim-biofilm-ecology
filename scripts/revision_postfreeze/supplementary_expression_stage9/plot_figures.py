#!/usr/bin/env python3
"""Render the four supplementary expression figures from packaged source tables."""
from pathlib import Path
import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
P=Path(__file__).resolve().parent
D=pd.read_csv(P/'all_MAG_functional_expression.tsv.gz',sep='\t').set_index(['figure','MAG','sample','marker']);M=pd.read_csv(P/'MAG_reference.tsv',sep='\t').set_index('MAG');SEL=pd.read_csv(P/'population_selection.tsv',sep='\t');plt.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'svg.fonttype':'none','font.size':9})
sets={'Interaction':[('Flagellum','Flagellum'),('T4aP','T4aP'),('MSHA','MSHA'),('Tad','Tad'),('T1SS','T1SS'),('T2SS','T2SS'),('T3SS','T3SS'),('T5aSS','T5aSS'),('T5bSS','T5bSS'),('T6SS','T6SS'),('T9SS','T9SS')], 'CAZymes':[('Marine polysaccharides','Marine polysaccharides'),('Oligosaccharides','Oligosaccharides'),('Cell-wall glycans','Cell-wall glycans'),('Storage glucans','Storage glucans'),('Other GH/PL','Other GH/PL'),('Extracellular GH16','Extracellular GH16'),('Other extracellular GH/PL','Other extracellular GH/PL')], 'Peptidases':[('Peptide processing','Peptide processing'),('Envelope associated','Envelope-associated'),('Protein hydrolysis candidates','Protein hydrolysis candidates'),('Other peptidases','Other peptidases'),('Extracellular peptidases','Extracellular peptidases')], 'Transporters':[('POT_PTR','POT/PTR'),('Opp_Dpp','Opp/Dpp'),('SusCD_RagAB_like','SusCD/RagAB-like'),('Peptide_nickel_ambiguous','Peptide/nickel (ambig.)')]}
def size(v):return 2.8+1.85*(np.log10(max(v,.001))+3)
def pct(v):return f'{v:.1f}' if v>=1 else f'{v:.2f}' if v>=.01 else '<0.01' if v>0 else '0'
def color(f,k):
    if f=='Interaction':return '#427f79' if k in ['Flagellum','T4aP','MSHA','Tad'] else '#5275a1'
    if f=='CAZymes':return '#b66f2c' if 'extracellular' in k.lower() else '#5986a0'
    if f=='Peptidases':return '#b66f2c' if 'extracellular' in k.lower() else '#668b70'
    return '#8e8e8e' if 'ambiguous' in k else '#745399'
def draw(f,ks):
    ns=SEL[SEL.figure==f].groupby('panel').size(); heights=[ns['Eggs']*.40,ns['Plastic']*.245];rowmax=max(heights);headerless=f in ('Interaction','CAZymes');top_margin=.45 if f=='Interaction' else 1.38 if f=='CAZymes' else 1.55;H=rowmax+top_margin+1.0;pw=1.65+1.6+len(ks)*.45+.25;W=2*pw+.40;fig=plt.figure(figsize=(W,H),facecolor='white');top=1-top_margin/H
    for n,(panel,samples) in enumerate([('Eggs',['PT9','PT10']),('Plastic',['PM39'])]):
        z=SEL[(SEL.figure==f)&(SEL.panel==panel)].sort_values(['max_RNA_pct','MAG'],ascending=[False,True]);mags=z.MAG.tolist();N=len(mags);h=heights[n]/H;left=(.12+n*(pw+.4)+1.65)/W;ax=fig.add_axes([left,top-h,1.6/W,h]);bx=fig.add_axes([left+1.8/W,top-h,len(ks)*.45/W,h],sharey=ax)
        for i,r in enumerate(z.itertuples(index=False)):
            g=r.MAG;t=M.loc[g,'genus'];t=M.loc[g,'order'] if pd.isna(t) or t in ['Unclassified','Unknown','-'] else t;t=str(t);t=t[:24]+'…' if len(t)>25 else t
            if i%2==0:
                for a in (ax,bx):a.axhspan(i-.5,i+.5,color='#f3f3f3',zorder=0)
            ax.text(-.045,i,g+('' if r.main_MAG else '†')+'  '+t,transform=ax.get_yaxis_transform(),ha='right',va='center',fontsize=7.2)
            for j,s in enumerate(samples):
                y=i+([-0.23,.23][j] if n==0 else 0);v=M.loc[g,s+'_MAG_TPM']/1e4
                ax.barh(y,v,height=.29 if n==0 else .60,color='#555555' if j==0 else '#bbbbbb',zorder=3)
                ax.text(v+(1.2 if n==0 else .52),y,pct(v),ha='left',va='center',fontsize=7,zorder=4)
                for k,(marker,_) in enumerate(ks):
                    d=D.loc[(f,g,s,marker)];value=d.mean_pct
                    if not d.target_CDS:continue
                    if pd.notna(value) and value>0:bx.plot(k,y,'o',ms=size(value),mfc=color(f,marker),mec='none',zorder=4)
                    else:bx.plot(k,y,'o',ms=4.3,mfc='none',mec='#999999',mew=.75,zorder=4)
        ax.set_ylim(N-.5,-.5);ax.set_xlim(0,87 if n==0 else 36);ax.set_xticks([0,20,40,60,80] if n==0 else [0,10,20,30]);ax.set_yticks([]);ax.set_axisbelow(True);ax.grid(axis='x',color='#ddd',lw=.65);ax.tick_params(axis='x',labelsize=8,length=2);ax.set_xlabel('MAG-assigned TPM (%)',fontsize=8)
        for sp in ['top','left','right']:ax.spines[sp].set_visible(False)
        ax.spines['bottom'].set_color('#666666');bx.set_xlim(-.5,len(ks)-.5);bx.set_yticks([]);bx.set_xticks(range(len(ks)),[v for _,v in ks],rotation=45 if f!='Interaction' else 0,ha='left' if f!='Interaction' else 'center',rotation_mode='anchor',fontsize=8);bx.xaxis.tick_top();bx.tick_params(length=0,pad=4)
        for sp in bx.spines.values():sp.set_visible(False)
        fig.text((.12+n*(pw+.4))/W,1-.16/H,'a' if n==0 else 'b',fontsize=12,fontweight='bold')
        if not headerless:fig.text(left,1-.16/H,'PT9 / PT10' if n==0 else 'PM39',fontsize=9)
    hs=[Line2D([],[],marker='o',ls='none',mfc='#555555',mec='none',ms=size(v),label=l) for v,l in zip([.001,.01,.1,1,10],['≤0.001','0.01','0.1','1','10'])];fig.legend(handles=hs,title='Mean CDS TPM (% of MAG TPM)',loc='lower center',bbox_to_anchor=(.68,.025/H),ncol=5,frameon=False,fontsize=8,title_fontsize=8.5,columnspacing=.8,handletextpad=.3);fig.legend(handles=[Patch(facecolor='#555555',label='PT9 / PM39'),Patch(facecolor='#bbbbbb',label='PT10')],loc='lower left',bbox_to_anchor=(.12/W,.025/H),ncol=2,frameon=False,fontsize=8,columnspacing=.8)
    for ext in ['pdf','svg','png']:fig.savefig(P/f'Supp_{f}.{ext}',dpi=240,facecolor='white',bbox_inches='tight',pad_inches=.15)
    plt.close(fig)
if __name__=="__main__":
    import sys
    for f,k in sets.items():
        if len(sys.argv)==1 or f in sys.argv[1:]:draw(f,k)
