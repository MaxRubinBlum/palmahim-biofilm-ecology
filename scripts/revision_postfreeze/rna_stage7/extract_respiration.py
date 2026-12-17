#!/usr/bin/env python3
"""Quantify respiratory KO candidates and export focal sequence/context evidence.
Not a sequence-validated physiological classification. No remapping or changes to the RNA freeze.
"""
import argparse, hashlib, re, itertools
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
from quantify_reference import quantify, sha, EXPECTED_SHA
P=Path(__file__).resolve().parent
S=['PT9','PT10','PM39']

def read(p,**kw):return pd.read_csv(p,sep='\t',**kw)
def write(d,p):d.to_csv(p,sep='\t',index=False,float_format='%.10g')
def check(condition,message):
    if not condition:raise ValueError(message)

def fasta(path):
    header=None;parts=[]
    with path.open() as f:
        for line in f:
            if line.startswith('>'):
                if header is not None:yield header,''.join(parts).upper().rstrip('*')
                header=line[1:].strip();parts=[]
            else:parts.append(line.strip())
        if header is not None:yield header,''.join(parts).upper().rstrip('*')

# A compact neighborhood is evidence for a recovered cluster, not operon expression.
# These are minimum core-role definitions, intentionally not complete KEGG modules.
RULES={
'CoxA': [('CoxA','CoxB','CoxC'),('CoxAC','CoxB')],
'Cbb3':[('CcoN','CcoO','CcoP'),('CcoNO','CcoP')],
'Bd':[('CydA','CydB')], 'Bo3':[('CyoB','CyoA','CyoC','CyoD')],
'Nar_Nxr':[('NarG_NxrA','NarH_NxrB','NarI')], 'Nap':[('NapA','NapB')],
'Nor':[('NorB','NorC')], 'Nrf':[('NrfA','NrfH')],
}

def context_summary(reg,x):
    groups={k:g for k,g in reg.groupby(['MAG','trait'])}
    counts=x.set_index('gene');out=[]
    for r in reg.loc[reg.plot_marker==1].itertuples():
        if r.trait not in RULES:continue
        contig,orf=r.gene.rsplit('_',1);orf=int(orf)
        part=groups[r.MAG,r.trait].copy();part['contig']=part.gene.str.rsplit('_',n=1).str[0];part['orf']=part.gene.str.rsplit('_',n=1).str[1].astype(int)
        part=part[(part.contig==contig)&((part.orf-orf).abs()<=8)]
        possibilities=[]
        for roles in RULES[r.trait]:
            if r.role not in roles:continue
            pools=[[r.gene] if role==r.role else part.loc[part.role==role,'gene'].unique().tolist() for role in roles]
            for genes in itertools.product(*pools):
                nums=[int(g.rsplit('_',1)[1]) for g in genes]
                if len(set(genes))==len(roles) and max(nums)-min(nums)<=8:
                    possibilities.append((roles,genes))
        row=dict(MAG=r.MAG,trait=r.trait,anchor=r.gene,anchor_KO=r.KO,anchor_role=r.role,local_core_candidate=bool(possibilities),local_core_count=len(possibilities),local_core_examples=';'.join(','.join(g) for _,g in possibilities[:10]),same_contig_roles=';'.join(sorted(set(part.role))))
        for s in S:row[s+'_core_codetected_ge5']=any(all(counts.loc[g,s]>=5 for g in genes) for _,genes in possibilities) if possibilities else None
        out.append(row)
    return pd.DataFrame(out)

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--revision',type=Path,default=Path.cwd());ap.add_argument('--faa',type=Path);ap.add_argument('--out',type=Path,default=P/'results');a=ap.parse_args()
    rev=a.revision.resolve(); out=a.out.resolve();check(not out.exists(),f'Output already exists: {out}; rename it before rerunning.')
    count=rev/'RNA_stage4_QC/results/strand_2.tsv';faa=a.faa or rev.parent/'methylo/pmmo/all_MAGs.faa'
    for f in [count,faa]:check(f.is_file(),f'Missing input: {f}')
    check(sha(count)==EXPECTED_SHA,'Count matrix differs from frozen strand-2 input')
    with count.open() as f:header=f.readline()
    check('featureCounts v1.6.2' in header and '"-s" "2"' in header,'Unexpected featureCounts header')
    reg=read(P/'respiratory_registry.tsv');pop=read(P/'displayed_populations.tsv');focal=set(pop.MAG)
    mag=read(P/'MAG_expression.tsv');c1=read(P/'C1_expression_reference.tsv');check(reg.gene.str.split('_').str[0].eq(reg.MAG).all(),'Inconsistent gene/MAG IDs')
    check(len(focal)==20 and len(mag)==565,'Unexpected MAG cohort')
    out.mkdir(parents=True)
    # Reuse the frozen stage-6 quantifier verbatim: count totals, all 565 MAG TPM values,
    # and 628 reference C1 CDS must match. All CDS, not respiratory targets alone, define TPM.
    x=quantify(count,set(reg.gene),mag,c1)
    check(x.gene.is_unique and set(x.gene)==set(reg.gene),'Target CDS mismatch')
    overlap=read(P/'overlap_RNA_reference.tsv'); keys=['gene','MAG','Chr','Start','End','Strand','Length']
    audit=overlap.merge(x,on=keys,validate='1:1',suffixes=('_ref',''))
    check(len(audit)==len(overlap)==55,'Previously frozen overlapping CDS differ')
    for s in S:
        check(audit[s].eq(audit[s+'_ref']).all(),f'Previously frozen {s} counts differ')
        np.testing.assert_allclose(audit[s+'_TPM'],audit[s+'_TPM_ref'],rtol=1e-8,atol=1e-8)
    # Export all candidate proteins with exact coordinate checks; focal complete proteomes
    # are also useful for a narrow HMM follow-up if the legacy KOfam assignments missed genes.
    lookup=x.set_index('gene'); wanted=set(reg.gene);found=set();meta=[];near=[];seen_focal=set()
    wanted_focal=set(reg.loc[reg.displayed,'gene']);neighbor_ids=set()
    for g in wanted_focal:
        c,i=g.rsplit('_',1);neighbor_ids.update(f'{c}_{j}' for j in range(max(1,int(i)-5),int(i)+6))
    # MAG124 NarI/J-containing contigs warrant review even without a NarG hit.
    nar=reg[(reg.MAG=='MAG124')&(reg.trait=='Nar_Nxr')]
    for g in nar.gene:
        c,i=g.rsplit('_',1);neighbor_ids.update(f'{c}_{j}' for j in range(max(1,int(i)-8),int(i)+9))
    with (out/'respiratory_candidates.faa').open('w') as prot,(out/'MAG124_proteome.faa').open('w') as m124,(out/'focal_neighborhoods.faa').open('w') as neigh:
        n=0
        for h,seq in fasta(faa):
            n+=1;parts=h.split(' # ');g=parts[0].split()[0];m=g.split('_')[0]
            if m in focal:
                check(g not in seen_focal,f'Duplicate focal gene {g}');seen_focal.add(g)
            if g not in wanted and g not in neighbor_ids and m!='MAG124':continue
            check(len(parts)>=5,f'Unexpected Prodigal FASTA header: {h}')
            st,en,strand=map(int,parts[1:4]);strand='+' if strand==1 else '-' if strand==-1 else '?';partial=re.search(r'partial=([01]{2})',parts[4]);partial=partial.group(1) if partial else 'unknown'
            if m=='MAG124':m124.write(f'>{h}\n{seq}\n')
            if g in neighbor_ids:
                neigh.write(f'>{h}\n{seq}\n');near.append(dict(gene=g,MAG=m,Chr=g.rsplit('_',1)[0],Start=st,End=en,Strand=strand,aa_length=len(seq),partial=partial))
            if g in wanted:
                check(g not in found,f'Duplicate target {g}');found.add(g);r=lookup.loc[g]
                check((r.Chr,r.Start,r.End,r.Strand)==(g.rsplit('_',1)[0],st,en,strand),f'FASTA/count coordinate mismatch: {g}')
                check((en-st+1)//3-len(seq) in (0,1),f'FASTA/count length mismatch: {g}')
                prot.write(f'>{h}\n{seq}\n');meta.append(dict(gene=g,protein_aa=len(seq),partial=partial,protein_sha256=hashlib.sha256(seq.encode()).hexdigest()))
    check(n==1954679 and found==wanted,'Protein reference size or target membership differs')
    meta=pd.DataFrame(meta);write(pd.DataFrame(near),out/'focal_neighborhoods.tsv')
    x=x.merge(meta,on='gene',validate='1:1');write(x,out/'distinct_CDS_expression.tsv')
    e=reg.merge(x,on=['gene','MAG'],validate='m:1');write(e,out/'gene_evidence_expression.tsv')
    contexts=context_summary(reg,x);write(contexts,out/'local_core_evidence.tsv')
    # Catalytic marker only, deduplicated by trait/gene. Partners retained in the evidence table.
    # Below-threshold genes count in the denominator, as in Figures 6–7.
    markers=e[e.plot_marker==1].drop_duplicates(['trait','gene']);rows=[];ref=mag.set_index('MAG')
    for trait in read(P/'marker_panel.tsv').trait.unique():
        d=markers[markers.trait==trait]
        for s in S:
            z=d.groupby('MAG').agg(target_CDS=(s,'size'),detected_CDS=(s,lambda v:(v>0).sum()),CDS_ge5=(s,lambda v:(v>=5).sum()),TPM=(s+'_TPM','sum'))
            z['TPM_ge5']=d[s+'_TPM'].where(d[s]>=5,0).groupby(d.MAG).sum();z=z.reindex(ref.index,fill_value=0)
            z['MAG_TPM']=ref[s+'_MAG_TPM'];z['mean_TPM_per_CDS_ge5']=z.TPM_ge5/z.target_CDS.replace(0,np.nan);z['mean_within_MAG_pct_per_CDS_ge5']=100*z.mean_TPM_per_CDS_ge5/z.MAG_TPM.replace(0,np.nan);z['mean_TPM_per_CDS_unfiltered']=z.TPM/z.target_CDS.replace(0,np.nan)
            z['sample']=s;z['trait']=trait;rows.append(z.reset_index())
    tab=pd.concat(rows,ignore_index=True);check(len(tab)==565*len(read(P/'marker_panel.tsv').trait.unique())*3,'Unexpected output dimension')
    write(tab,out/'all_MAG_respiratory_expression.tsv');display=pop.merge(tab,on=['MAG','sample'],validate='1:m');write(display,out/'displayed_respiratory_expression.tsv')
    summary=display.groupby(['figure','sample','trait']).agg(MAGs_with_marker=('target_CDS',lambda v:(v>0).sum()),MAGs_ge5=('CDS_ge5',lambda v:(v>0).sum()),TPM_ge5=('TPM_ge5','sum')).reset_index();write(summary,out/'displayed_summary.tsv')
    write(e[e.MAG=='MAG124'],out/'MAG124_respiratory_review.tsv')
    write(pd.DataFrame([{'file':str(f),'sha256':sha(f)} for f in [count,faa,P/'respiratory_registry.tsv',P/'marker_panel.tsv',P/'MAG_expression.tsv',P/'C1_expression_reference.tsv',P/'displayed_populations.tsv']]),out/'input_SHA256.tsv')
    print(summary.to_string(index=False));print('PASS: matched frozen count matrix, MAG TPM and C1 reference; exported',len(x),'candidate CDS. Biological annotation review remains required.')

if __name__=='__main__':main()
