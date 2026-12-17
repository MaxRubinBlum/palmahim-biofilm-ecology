#!/usr/bin/env python3
"""METABOLIC HMM candidates, frozen RNA counts, exact protein coordinates, Nar context."""
from pathlib import Path
import argparse,hashlib,re
import numpy as np
import pandas as pd
from quantify_reference import quantify,sha,EXPECTED_SHA
P=Path(__file__).resolve().parent
S=['PT9','PT10','PM39']
def read(p): return pd.read_csv(p,sep='\t')
def write(d,p): d.to_csv(p,sep='\t',index=False,float_format='%.10g')
def fasta(p):
    h=None; seq=[]
    with p.open() as f:
        for l in f:
            if l.startswith('>'):
                if h is not None: yield h,''.join(seq).upper().rstrip('*')
                h=l[1:].strip();seq=[]
            else:seq.append(l.strip())
    if h is not None:yield h,''.join(seq).upper().rstrip('*')
def main():
    a=argparse.ArgumentParser();a.add_argument('--revision',type=Path,default=Path.cwd());a.add_argument('--faa',type=Path);args=a.parse_args();rev=args.revision.resolve()
    count=rev/'RNA_stage4_QC/results/strand_2.tsv';faa=args.faa or rev.parent/'methylo/pmmo/all_MAGs.faa'
    assert sha(count)==EXPECTED_SHA
    assert sha(faa)=='b0ff37e68dd12652c1ea9aa63cd060b7f62924797a3a951566c75cef9eff2e94'
    reg=read(P/'METABOLIC_gene_registry.tsv');mag=read(P/'MAG_expression.tsv');c1=read(P/'C1_expression_reference.tsv');old=read(P/'legacy_overlap.tsv');pop=read(P/'displayed_populations.tsv')
    assert reg.gene.nunique()==3658 and len(reg)==3780
    out=P/'results';out.mkdir(exist_ok=False)
    x=quantify(count,set(reg.gene),mag,c1)
    keys=['gene','MAG','Chr','Start','End','Strand','Length'];chk=old.merge(x,on=keys,validate='1:1',suffixes=('_ref',''))
    assert len(chk)==len(old)==3329
    for s in S:
        assert chk[s].eq(chk[s+'_ref']).all()
        np.testing.assert_allclose(chk[s+'_TPM'],chk[s+'_TPM_ref'],rtol=1e-8,atol=1e-8)
    lookup=x.set_index('gene');wanted=set(reg.gene);found=set();meta=[];neighborhood=set()
    for g in reg.loc[reg.marker.isin(['narG','narH','nxrA','nxrB']),'gene']:
        c,i=g.rsplit('_',1);neighborhood.update(f'{c}_{j}' for j in range(max(1,int(i)-5),int(i)+6))
    neigh=[]
    with (out/'marker_proteins.faa').open('w') as prot,(out/'Nar_Nxr_neighborhoods.faa').open('w') as nfile:
        for h,seq in fasta(faa):
            g=h.split()[0]
            if g not in wanted and g not in neighborhood:continue
            p=h.split(' # ');st,en,strand=int(p[1]),int(p[2]),int(p[3]);strand='+' if strand==1 else '-';partial=re.search(r'partial=([01]{2})',p[4]);row=dict(gene=g,Chr=g.rsplit('_',1)[0],Start=st,End=en,Strand=strand,protein_aa=len(seq),partial=partial.group(1) if partial else 'unknown',protein_sha256=hashlib.sha256(seq.encode()).hexdigest())
            if g in neighborhood:
                nfile.write(f'>{h}\n{seq}\n');neigh.append(row)
            if g in wanted:
                assert g not in found;found.add(g);r=lookup.loc[g];assert (r.Chr,r.Start,r.End,r.Strand)==(row['Chr'],st,en,strand);assert (en-st+1)//3-len(seq) in (0,1)
                prot.write(f'>{h}\n{seq}\n');meta.append({k:row[k] for k in ['gene','protein_aa','partial','protein_sha256']})
    assert found==wanted
    x=x.merge(pd.DataFrame(meta),on='gene',validate='1:1');write(x,out/'distinct_CDS_expression.tsv');write(pd.DataFrame(neigh),out/'Nar_Nxr_neighborhoods.tsv')
    e=reg.merge(x,on=['MAG','gene'],validate='m:1');write(e,out/'METABOLIC_gene_expression.tsv')
    # Same per-gene metric as figures. Keep all markers separate; no pathway-completion inference.
    ref=mag.set_index('MAG');results=[]
    for marker,d in e.groupby('marker'):
        d=d.drop_duplicates('gene')
        for s in S:
            z=d.groupby('MAG').agg(target_CDS=(s,'size'),CDS_ge5=(s,lambda v:(v>=5).sum()),TPM=(s+'_TPM','sum'));z['TPM_ge5']=d[s+'_TPM'].where(d[s]>=5,0).groupby(d.MAG).sum();z=z.reindex(ref.index,fill_value=0);z['MAG_TPM']=ref[s+'_MAG_TPM'];z['mean_TPM_per_CDS_ge5']=z.TPM_ge5/z.target_CDS.replace(0,np.nan);z['mean_within_MAG_pct_per_CDS_ge5']=100*z.mean_TPM_per_CDS_ge5/z.MAG_TPM.replace(0,np.nan);z['sample']=s;z['marker']=marker;results.append(z.reset_index())
    tab=pd.concat(results,ignore_index=True);write(tab,out/'all_MAG_marker_expression.tsv');display=pop.merge(tab,on=['MAG','sample'],validate='1:m');write(display,out/'displayed_marker_expression.tsv')
    write(display.groupby(['figure','sample','marker']).agg(MAGs_with_marker=('target_CDS',lambda v:(v>0).sum()),MAGs_ge5=('CDS_ge5',lambda v:(v>0).sum()),TPM_ge5=('TPM_ge5','sum')).reset_index(),out/'displayed_summary.tsv')
    write(pd.DataFrame([{'file':str(f),'sha256':sha(f)} for f in [count,faa,P/'METABOLIC_gene_registry.tsv',P/'legacy_overlap.tsv']]),out/'input_SHA256.tsv');print('PASS: frozen RNA reference, 3329 overlapping CDS, all 3658 target protein/count coordinates verified.')
if __name__=='__main__':main()
