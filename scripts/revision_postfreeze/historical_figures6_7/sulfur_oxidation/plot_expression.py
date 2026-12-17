from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.colors import to_rgb
P=Path(__file__).resolve().parent
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'svg.fonttype':'none'})
roles={'Canonical MMO cluster':'#306e98','Canonical MMO α only':'#719fc0','Sulfur + C-fixation potential':'#aa493d','Sulfur; C-fixation unresolved':'#d58931','Other C-fixation potential':'#518c56','Other':'#818181'}
labels={'Canonical MMO cluster':'Canonical methanotroph','Canonical MMO α only':'Canonical MMO α only','Sulfur + C-fixation potential':'Sulfur oxidizer\nC-fixation potential','Sulfur; C-fixation unresolved':'Sulfur oxidizer\nC-fixation unresolved','Other C-fixation potential':'Other C-fixation potential','Other':'Other'}
traits=[('CH4','CH₄','#306e98'),('C1','C1','#306e98'),('Sulfur','Sulfur\noxidation','#d58931'),('RuBisCO','RuBisCO','#518c56'),('Corrin','Corrin','#9765a3'),('BtuB','BtuB','#9765a3'),('GH/PL','GH/PL','#477e73'),('Peptidases','Pept.','#477e73'),('T4aP','T4aP','#525252'),('Tad','Tad','#525252'),('Secretion','Secr.','#525252')]
def pale(c):return tuple(.37*x+.63 for x in to_rgb(c))
def size(v):return 3.5+2.6*(np.log10(max(v,.001))+3)
def pct(v):return f'{v:.1f}%' if v>=1 else f'{v:.2f}%' if v>=.01 else '<0.01%' if v>0 else '0%'
def draw(n):
    d=pd.read_csv(P/f'Figure_{n}_population_data.tsv',sep='\t');q=pd.read_csv(P/f'Figure_{n}_bubble_data.tsv',sep='\t').set_index(['MAG','trait']);mags=d.MAG.drop_duplicates().tolist();samples=d['sample'].drop_duplicates().tolist();egg=n==6
    N=len(mags);fig=plt.figure(figsize=(13.4,6.45),facecolor='white')
    gs=fig.add_gridspec(1,2,left=.14,right=.99,top=.83,bottom=.22,wspace=.115,width_ratios=[3.0,8.4]);ax=fig.add_subplot(gs[0]);bx=fig.add_subplot(gs[1],sharey=ax)
    for i,mag in enumerate(mags):
        z=d[d.MAG==mag].set_index('sample').loc[samples];r=z.iloc[0];col=roles[r.role]
        if i%2==0:bx.axhspan(i-.5,i+.5,color='#f3f3f3',zorder=0)
        if r.illustrative and not d[d.MAG==mags[i-1]].iloc[0].illustrative:
            for a in [ax,bx]:a.axhline(i-.5,color='.65',lw=.7,ls=(0,(3,3)))
        ax.text(-.035,i,mag+('†' if r.illustrative else '')+'\n'+r.taxon,transform=ax.get_yaxis_transform(),ha='right',va='center',fontsize=9,linespacing=1.1)
        for j,s in enumerate(samples):
            v=z.loc[s,'RNA_pct'];y=i+([-0.19,.19][j] if egg else 0)
            ax.barh(y,v,height=.30 if egg else .54,color=col if j==0 else pale(col),edgecolor=col if j else 'none',linewidth=.6 if j else 0,zorder=3)
            ax.text(v+(.9 if egg else .4),y,pct(v),ha='left',va='center',fontsize=7.7 if egg else 8.5,zorder=4)
        v=z.DNA_pct.mean();bx.text(0,i,pct(v).replace('%',''),ha='center',va='center',fontsize=8.1,color='#555555')
        for x,(k,lab,color) in enumerate(traits,1):
            a=q.loc[(mag,k)]
            if not a.genomic:continue
            if a.display_pct>0:
                bx.plot(x,i,marker='o',ls='none',ms=size(a.display_pct),mfc=color,mec='none',zorder=4)
            else:bx.plot(x,i,marker='o',ls='none',ms=6,fillstyle='none',mec='#999999',mew=.85,zorder=4)
        bx.plot([11.77,11.77],[i-.27,i+.27],color=col,lw=3,solid_capstyle='butt')
        bx.text(12.02,i,labels[r.role],ha='left',va='center',fontsize=8.5)
    ax.set_ylim(N-.5,-.5);ax.set_xlim(0,85 if egg else 35);ax.set_xticks([0,20,40,60,80] if egg else [0,10,20,30]);ax.set_yticks([]);ax.set_axisbelow(True);ax.grid(axis='x',color='#e4e4e4',lw=.7);ax.tick_params(axis='x',labelsize=8.5,length=3)
    ax.set_xlabel('Relative transcript abundance\n(% of MAG-assigned TPM)',fontsize=9,labelpad=7)
    for sp in ['top','left','right']:ax.spines[sp].set_visible(False)
    ax.spines['bottom'].set_color('#666666')
    bx.set_xlim(-.65,15.75);bx.set_yticks([]);bx.set_xticks(range(12),['DNA\n(%)']+[x[1] for x in traits],fontsize=8.0);bx.xaxis.tick_top();bx.tick_params(length=0,pad=5)
    bx.get_xticklabels()[3].set_fontsize(6.8)
    bx.get_xticklabels()[4].set_fontsize(7.4)
    for sp in bx.spines.values():sp.set_visible(False)
    bx.text(12.02,1.012,'Strategy (genomic)',transform=bx.get_xaxis_transform(),ha='left',va='bottom',fontsize=8.7)
    ax.text(0,1.13,'a  Genome-resolved transcription',transform=ax.transAxes,fontsize=11.2,fontweight='bold')
    bx.text(0,1.13,'b  Ecological trait matrix',transform=bx.transAxes,fontsize=11.2,fontweight='bold')
    hs=[Line2D([],[],marker='o',ls='none',mfc='#555555',mec='none',ms=size(v),label=l) for v,l in zip([.001,.01,.1,1,10],['≤0.001','0.01','0.1','1','10'])]
    fig.legend(handles=hs,title='Functional transcripts (% of own MAG TPM; log diameter)'+(' · egg summary' if egg else ''),loc='lower left',bbox_to_anchor=(.40,.085),ncol=5,frameon=False,fontsize=8.5,title_fontsize=9,handletextpad=.4,columnspacing=1.0)
    hs=[Line2D([],[],marker='o',ls='none',mfc='none',mec='#999999',ms=6,label='Genomic evidence; RNA criterion unmet')]
    fig.legend(handles=hs,loc='lower right',bbox_to_anchor=(.99,.085),frameon=False,fontsize=8.3,handletextpad=.4)
    if egg:fig.legend(handles=[Patch(facecolor='#777777',label='PT9'),Patch(facecolor=pale('#777777'),edgecolor='#777777',label='PT10')],loc='lower left',bbox_to_anchor=(.14,.065),ncol=2,frameon=False,fontsize=8,handlelength=1.6,title='Egg libraries',title_fontsize=8.5)
    fig.text(.14,.032,('† Illustrative MAG; DNA mean across eggs.  ' if egg else '')+'Blank = no qualifying genomic target.  C1 = MDH or FDH; Secr. = T2SS/T6SS.  Filled circles require ≥5 fragments/CDS; sulfur oxidation requires diagnostic co-detection.',fontsize=8,color='#333333')
    for ext in ['pdf','svg','png']:fig.savefig(P/f'Figure_{n}_expression.{ext}',dpi=350,facecolor='white',bbox_inches='tight',pad_inches=.15)
    plt.close(fig)
for n in [6,7]:draw(n)
