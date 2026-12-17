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
ap=argparse.ArgumentParser();ap.add_argument('--freeze',type=Path,default=P.parent/'Palmahim_revision_RNA_freeze_v1.zip');ap.add_argument('--previous',type=Path,default=P.parent/'Palmahim_Figures6_7_C1_split.zip');ap.add_argument('--plot-only',action='store_true');a=ap.parse_args()
traits=[('PmoA','PmoA'),('PmoB','PmoB'),('PmoC','PmoC'),('XoxF5','XoxF5'),('MxaF','MxaF'),('FDH_soluble','FDH\nsol.'),('FDH_respiratory','FDH\nresp.'),('SQR','SQR'),('FccAB','FccAB'),('DsrAB','DsrAB'),('SoeABC','SoeABC'),('Sox','Sox'),('RuBisCO_I','RuBisCO\nI'),('RuBisCO_II','RuBisCO\nII'),('PRK','PRK'),('T4aP','T4aP'),('Tad','Tad'),('Secretion','Secr.')]
groups=[('Methane oxidation',0,2,'#2f6b99'),('Methanol',3,4,'#2f6b99'),('Formate',5,6,'#2f6b99'),('Sulfur oxidation markers',7,11,'#be782b'),('Carbon fixation',12,14,'#745399'),('Biofilm organization',15,17,'#555b61')]
colors={traits[j][0]:col for _,lo,hi,col in groups for j in range(lo,hi+1)}
if not a.plot_only:
    pop={}
    with zipfile.ZipFile(a.previous) as z:
        for n in [6,7]:
            path=next(p for p in z.namelist() if p.endswith(f'Figure_{n}_population_data.tsv'))
            pop[n]=pd.read_csv(z.open(path),sep='\t')[['MAG','sample','taxon','role','illustrative','RNA_pct','DNA_pct']]
    with zipfile.ZipFile(a.freeze) as z:
        pre='Palmahim_revision_RNA_freeze_v1/'
        m=pd.read_csv(z.open(pre+'MAG_expression.tsv'),sep='\t').set_index('MAG');g=pd.read_csv(z.open(pre+'target_CDS_expression.tsv.gz'),sep='\t',compression='gzip').set_index('gene')
        manifest=pd.read_csv(z.open(pre+'archive_manifest.tsv'),sep='\t').set_index('archive');arc={};hashes=[]
        for name in ['RNA_stage4b_strand2_results.zip','RNA_stage6_final_results.zip']:
            b=z.read(pre+'archives/'+name);assert sha(b)==manifest.loc[name,'sha256'];arc[name]=zipfile.ZipFile(io.BytesIO(b));hashes.append((name,sha(b)))
        for name in ['MAG_expression.tsv','target_CDS_expression.tsv.gz']:hashes.append((name,sha(z.read(pre+name))))
    hashes.append((a.previous.name,sha(a.previous.read_bytes())))
    pd.DataFrame(hashes,columns=['source','sha256']).to_csv(P/'input_hashes.tsv',sep='\t',index=False)
    assert len(m)==565 and len(g)==75281 and g.index.is_unique
    for s in S:assert np.isclose(m[s+'_MAG_TPM'].sum(),1e6,rtol=1e-8)
    def read(stage,name):return pd.read_csv(arc[stage].open('results/'+name+'.tsv'),sep='\t',low_memory=False)
    c=read('RNA_stage4b_strand2_results.zip','C1_curated_gene_expression');sc=read('RNA_stage4b_strand2_results.zip','gene_expression_by_membership');modules=read('RNA_stage4b_strand2_results.zip','reviewed_module_detection');p=read('RNA_stage6_final_results.zip','polymer_gene_expression');i=read('RNA_stage6_final_results.zip','primary_system_CDS_membership')
    for d in [c,sc,p,i]:
        assert set(d.gene)<=set(g.index)
        assert (d.MAG.to_numpy()==g.loc[d.gene,'MAG'].to_numpy()).all()
        for s in S:
            if s in d:assert np.array_equal(d[s].to_numpy(),g.loc[d.gene,s].to_numpy())
            if s+'_TPM' in d:assert np.allclose(d[s+'_TPM'],g.loc[d.gene,s+'_TPM'],rtol=1e-8,atol=1e-9)
    member={};defs=[];all_rows=[];membership=[]
    def add(name,d,definition,marker_col=None):
        keys=sorted(set(d.gene));member[name]=keys;assert keys
        for k,t in d.groupby('gene'):
            markers=';'.join(sorted(set(t[marker_col].astype(str)))) if marker_col else name
            tiers=';'.join(sorted(set(t.tier.astype(str)))) if 'tier' in t else 'curated'
            membership.append((name,k,g.loc[k,'MAG'],markers,tiers))
        defs.append((name,definition,len(keys),g.loc[keys,'MAG'].nunique()))
    add('PmoA',c[(c.axis=='pMMO')&c.tier.isin(['complete_cluster','complete_alpha_only'])&(c.marker=='PmoA')],'Phylogenetically supported full-length PmoA; includes supported PmoA without recovered complete cluster.','marker')
    for sub in ['PmoB','PmoC']:
        add(sub,c[(c.axis=='pMMO')&(c.tier=='complete_cluster')&(c.marker==sub+'_candidate')],sub+' candidates from validated complete canonical pMMO clusters.','marker')
    mdh=c[(c.axis=='MDH')&c.tier.isin(['complete_residue_supported','partial_residue_supported'])]
    fdh=c[(c.axis=='FDH')&(c.tier=='context_supported')]
    for marker in ['XoxF5','MxaF','XoxF1']:
        add(marker,mdh[mdh.marker==marker],marker+'; complete or partial residue-supported MDH; XoxF1 retained in source data only.','marker')
    add('FDH_soluble',fdh[fdh.marker.isin(['AM1_FDH1_like','Metal_free_NAD_FDH'])],'Context-supported soluble FDH candidates (AM1 FDH1-like and metal-free NAD-dependent FDH).','marker')
    add('FDH_respiratory',fdh[fdh.marker=='FDH3_respiratory_candidate'],'Context-supported FDH3-like respiratory candidates; localization and physiological direction not established.','marker')
    assert set(member['XoxF5'])|set(member['MxaF'])|set(member['XoxF1'])==set(mdh.gene)
    assert set(member['FDH_soluble'])|set(member['FDH_respiratory'])==set(fdh.gene)
    for name,axis,tier in [('SQR','Sqr','strict'),('FccAB','FccAB_domain_pair','strict'),('DsrAB','DsrAB_oxidative','phylogeny_supported'),('SoeABC','SoeABC_cluster','strict'),('Sox','Sox_core','strict'),('PRK','PRK','strict')]:
        add(name,sc[(sc.axis==axis)&(sc.tier==tier)],axis+' | '+tier+(' (SoxAXBYZ core, not necessarily SoxCD)' if name=='Sox' else ' (validated forms I/II)' if name=='RuBisCO' else ''),'marker')
    for form in ['I','II']:
        add('RuBisCO_'+form,sc[(sc.axis=='RuBisCO')&(sc.tier=='strict')&(sc.marker=='Form_'+form)],'Validated RuBisCO Form '+form+'; independent of PRK recovery.','marker')
    for name in ['T4aP','Tad']:add(name,i[i.category==name],'Curated MacSyFinder system component genes; not proof of assembled system.')
    add('Secretion',i[i.category.isin(['T2SS','T6SS'])],'Deduplicated union of T2SS and T6SS component genes; not evidence of secretion.','category')
    mem=pd.DataFrame(membership,columns=['trait','gene','MAG','marker','evidence_tier']);mem.to_csv(P/'trait_gene_membership.tsv.gz',sep='\t',index=False,compression='gzip')
    pd.DataFrame(defs,columns=['trait','definition','distinct_CDS','MAGs']).to_csv(P/'trait_definitions.tsv',sep='\t',index=False)
    co=set()
    for name,axis,tier in [('FccAB','FccAB_domain_pair','strict'),('DsrAB','DsrAB_oxidative','phylogeny_supported'),('SoeABC','SoeABC_cluster','strict'),('Sox','Sox_core','strict')]:
        v=modules[(modules.axis==axis)&(modules.tier==tier)&(modules.min_fragments==5)&modules.module_codetected]
        co.update((name,r.MAG,r.sample) for r in v.itertuples())
    mdhfull=set(c.loc[(c.axis=='MDH')&(c.tier=='complete_residue_supported'),'MAG'])
    pmofull=set(c.loc[(c.axis=='pMMO')&(c.tier=='complete_cluster')&(c.marker=='PmoA'),'MAG'])
    for k,genes in member.items():
        d=g.loc[genes]
        for s in S:
            v=d.groupby('MAG').agg(target_CDS=(s,'size'),detected_CDS=(s,lambda x:(x>0).sum()),CDS_ge5=(s,lambda x:(x>=5).sum()),TPM=(s+'_TPM','sum'))
            v['TPM_ge5']=d[s+'_TPM'].where(d[s]>=5,0).groupby(d.MAG).sum();v=v.reindex(m.index,fill_value=0)
            v['MAG_TPM']=m[s+'_MAG_TPM'];v['within_MAG_pct_ge5']=100*v.TPM_ge5/v.MAG_TPM.replace(0,np.nan);v['sample']=s;v['trait']=k
            v['mean_TPM_per_CDS_ge5']=v.TPM_ge5/v.target_CDS.replace(0,np.nan)
            v['mean_within_MAG_pct_per_CDS_ge5']=v.within_MAG_pct_ge5/v.target_CDS.replace(0,np.nan)
            v['mean_TPM_per_CDS_unfiltered']=v.TPM/v.target_CDS.replace(0,np.nan)
            v['partial_MDH_only']=(k in ['XoxF5','MxaF','XoxF1'])&(~v.index.isin(mdhfull))&(v.target_CDS>0)
            v['PmoA_without_complete_cluster']=(k=='PmoA')&(~v.index.isin(pmofull))&(v.target_CDS>0)
            v['module_codetected_ge5']=[(k,x,s) in co if k in ['FccAB','DsrAB','SoeABC','Sox'] else pd.NA for x in v.index]
            all_rows.append(v.reset_index())
    allv=pd.concat(all_rows,ignore_index=True);assert len(allv)==565*len(member)*3
    allv.to_csv(P/'all_MAG_functional_transcription.tsv.gz',sep='\t',index=False,compression='gzip')
    for n,d in pop.items():
        for s,t in d.groupby('sample'):assert np.allclose(t.RNA_pct,t.MAG.map(m[s+'_MAG_TPM'])/1e4,rtol=1e-8)
        q=d[['MAG','sample']].merge(allv,on=['MAG','sample'],validate='one_to_many');assert len(q)==len(d)*len(member)
        q.to_csv(P/f'Figure_{n}_functional_data.tsv',sep='\t',index=False);d.to_csv(P/f'Figure_{n}_population_data.tsv',sep='\t',index=False)
        genes=mem[mem.MAG.isin(d.MAG)].merge(g.reset_index()[['gene','MAG','Length']+S+[s+'_TPM' for s in S]],on=['gene','MAG'],validate='many_to_one')
        genes.to_csv(P/f'Figure_{n}_gene_data.tsv.gz',sep='\t',index=False,compression='gzip')
    print(allv.groupby(['trait','sample']).TPM_ge5.sum().unstack().round(2).to_string())
    print('Max plotted within MAG pct:',max(pd.read_csv(P/f'Figure_{n}_functional_data.tsv',sep='\t').mean_within_MAG_pct_per_CDS_ge5.max() for n in [6,7]))

plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'svg.fonttype':'none'})
roles={'Canonical MMO cluster':'#306e98','Canonical MMO α only':'#83a9c6','Sulfur + C-fixation potential':'#a96624','Sulfur; C-fixation unresolved':'#d69b52','Other C-fixation potential':'#745399','Other':'#818181'}
labels={'Canonical MMO cluster':'Canonical methanotroph','Canonical MMO α only':'Methanotroph candidate\n(incomplete pMMO cluster)','Sulfur + C-fixation potential':'Sulfur oxidizer\nC-fixation potential','Sulfur; C-fixation unresolved':'Sulfur oxidizer\nC-fixation unresolved','Other C-fixation potential':'Other C-fixation potential','Other':'Other'}
def pale(c):return tuple(.38*x+.62 for x in to_rgb(c))
def size(v):return 2.8+1.85*(np.log10(max(v,.001))+3)
def pct(v):return f'{v:.1f}%' if v>=1 else f'{v:.2f}%' if v>=.01 else '<0.01%' if v>0 else '0%'
def dna(v):return pct(v).rstrip('%')
def draw(n):
    d=pd.read_csv(P/f'Figure_{n}_population_data.tsv',sep='\t');q=pd.read_csv(P/f'Figure_{n}_functional_data.tsv',sep='\t').set_index(['MAG','sample','trait']);mags=d.MAG.drop_duplicates().tolist();samples=d['sample'].drop_duplicates().tolist();egg=n==6;N=len(mags)
    # Physical row heights keep paired library symbols distinct; identical dot sizes in both figures.
    fig=plt.figure(figsize=(15.7,7.7 if egg else 6.45),facecolor='white')
    gs=fig.add_gridspec(1,2,left=.115,right=.985,top=.82,bottom=.22 if egg else .21,wspace=.07,width_ratios=[2.55,11.15]);ax=fig.add_subplot(gs[0]);bx=fig.add_subplot(gs[1],sharey=ax)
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
        bx.text(18.65,i,labels[r.role],ha='left',va='center',fontsize=8.4,linespacing=1.05)
    ax.set_ylim(N-.5,-.5);ax.set_xlim(0,85 if egg else 35);ax.set_xticks([0,20,40,60,80] if egg else [0,10,20,30]);ax.set_yticks([]);ax.set_axisbelow(True);ax.grid(axis='x',color='#e4e4e4',lw=.7);ax.tick_params(axis='x',labelsize=8.5,length=3)
    ax.set_xlabel('Relative transcript abundance\n(% of MAG-assigned TPM)',fontsize=9,labelpad=7)
    for sp in ['top','left','right']:ax.spines[sp].set_visible(False)
    ax.spines['bottom'].set_color('#666666')
    bx.set_xlim(-.65,23.25);bx.set_yticks([]);bx.set_xticks(range(len(traits)+1),['DNA\n(%)']+[x[1] for x in traits],fontsize=7.6);bx.xaxis.tick_top();bx.tick_params(length=0,pad=5)
    for j in [13,14]:bx.get_xticklabels()[j].set_fontsize(6.3)
    for sp in bx.spines.values():sp.set_visible(False)
    for lab,lo,hi,col in groups:
        l=lo+1;r=hi+1;bx.text((l+r)/2,1.14,lab,transform=bx.get_xaxis_transform(),ha='center',va='bottom',fontsize=8.4,color=col,fontweight='medium',linespacing=1.0)
        bx.plot([l-.36,r+.36],[1.12,1.12],transform=bx.get_xaxis_transform(),color=col,lw=.9,clip_on=False)
    bx.text(18.65,1.014,'Inferred strategy',transform=bx.get_xaxis_transform(),ha='left',va='bottom',fontsize=8.5)
    ax.text(0,1.23 if egg else 1.24,'a  MAG transcript abundance',transform=ax.transAxes,fontsize=11,fontweight='bold')
    bx.text(0,1.23 if egg else 1.24,'b  Functional transcription profiles',transform=bx.transAxes,fontsize=11,fontweight='bold')
    hs=[Line2D([],[],marker='o',ls='none',mfc='#555555',mec='none',ms=size(v),label=l) for v,l in zip([.001,.01,.1,1,10],['≤0.001','0.01','0.1','1','10'])]
    fig.legend(handles=hs,title='Mean per CDS (% of MAG TPM; log diameter)',loc='lower left',bbox_to_anchor=(.30,.065),ncol=5,frameon=False,fontsize=8.4,title_fontsize=8.7,handletextpad=.3,columnspacing=.8)
    hs=[Line2D([],[],marker='o',ls='none',mfc='none',mec='#999999',ms=4.3,label='Genomic target; RNA below threshold')]
    fig.legend(handles=hs,loc='lower right',bbox_to_anchor=(.995,.065),frameon=False,fontsize=8.1,handletextpad=.4)
    if egg:fig.legend(handles=[Patch(facecolor='#555555',label='PT9 (upper)'),Patch(facecolor=pale('#555555'),edgecolor='#555555',label='PT10 (lower)')],loc='lower left',bbox_to_anchor=(.125,.056),ncol=1,frameon=False,fontsize=8.2,handlelength=1.6)
    fig.text(.125,.027,('† Illustrative MAG.  ' if egg else '')+'Filled: ≥5 fragments per CDS; blank: no curated target. DsrAB = oxidative family; Sox = SoxAXBYZ; FDH sol./resp. = soluble/respiratory candidates; Secr. = T2SS/T6SS.',fontsize=8,color='#333333')
    for ext in ['pdf','svg','png']:fig.savefig(P/f'Figure_{n}_mean_CDS.{ext}',dpi=350,facecolor='white',bbox_inches='tight',pad_inches=.12)
    plt.close(fig)
for n in [6,7]:draw(n)
