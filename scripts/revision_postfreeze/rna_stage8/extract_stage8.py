#!/usr/bin/env python3
"""Quantify archived transporter candidates against the exact accepted strand-2 RNA matrix."""
from pathlib import Path
import argparse, hashlib, re
import numpy as np
import pandas as pd
from quantify_reference import quantify, sha, EXPECTED_SHA, S
from build_registry import GROUP, match, local_possible
P=Path(__file__).resolve().parent
PROTEOME_SHA='b0ff37e68dd12652c1ea9aa63cd060b7f62924797a3a951566c75cef9eff2e94'
KEYS=['gene','MAG','Chr','Start','End','Strand','Length']
def read(p):return pd.read_csv(p,sep='\t')
def write(d,p):d.to_csv(p,sep='\t',index=False,float_format='%.10g')
def fasta(p):
    h=None; seq=[]
    with p.open() as f:
        for l in f:
            if l.startswith('>'):
                if h is not None: yield h,''.join(seq).upper().rstrip('*')
                h=l[1:].strip();seq=[]
            else:seq.append(l.strip())
    if h is not None:yield h,''.join(seq).upper().rstrip('*')
def protein_check(x,faa,out):
    lookup=x.set_index('gene'); wanted=set(x.gene); found=set(); rows=[]
    with (out/'transporter_proteins.faa').open('w') as fo:
        for h,seq in fasta(faa):
            g=h.split()[0]
            if g not in wanted:continue
            assert g not in found; found.add(g)
            p=h.split(' # '); st,en,strand=int(p[1]),int(p[2]),int(p[3]); assert strand in (-1,1)
            strand='+' if strand==1 else '-'; partial=re.search(r'partial=([01]{2})',p[4]); assert partial is not None
            r=lookup.loc[g];assert (r.Chr,r.Start,r.End,r.Strand)==(g.rsplit('_',1)[0],st,en,strand),g
            assert (en-st+1)//3-len(seq) in (0,1),g
            rows.append(dict(gene=g,protein_aa=len(seq),partial=partial.group(1),protein_sha256=hashlib.sha256(seq.encode()).hexdigest()))
            fo.write(f'>{h}\n{seq}\n')
    assert found==wanted, f'Missing protein IDs: {sorted(wanted-found)[:20]}'
    return x.merge(pd.DataFrame(rows),on='gene',validate='1:1')

def summarize(e,mag,states,out):
    # Diagnostic subset excludes shared sugar ATPases. All-system evidence, including
    # ATPases and incomplete loci, remains in the detailed gene/role output.
    ref=mag.set_index('MAG'); results=[]; memberships=[]
    for tier,mask in [('genome_complete',e.complete_role),('local_complete',e.local_role)]:
        sel=e[mask & e.diagnostic_for_summary]
        for dim,labels in [('system',sorted(GROUP)),('category',sorted(set(GROUP.values())))]:
            for label in labels:
                d=sel[sel[dim]==label].drop_duplicates('gene')
                members=d[['MAG','gene']].assign(tier=tier,dimension=dim,marker=label);memberships.append(members)
                for s in S:
                    z=d.groupby('MAG').agg(target_CDS=('gene','size'),CDS_ge5=(s,lambda v:(v>=5).sum()),TPM=(s+'_TPM','sum'))
                    z['TPM_ge5']=d[s+'_TPM'].where(d[s]>=5,0).groupby(d.MAG).sum()
                    z=z.reindex(ref.index,fill_value=0);z['MAG_TPM']=ref[s+'_MAG_TPM'];z['mean_TPM_per_CDS_ge5']=z.TPM_ge5/z.target_CDS.replace(0,np.nan);z['mean_within_MAG_pct_per_CDS_ge5']=100*z.mean_TPM_per_CDS_ge5/z.MAG_TPM.replace(0,np.nan);z['sample']=s;z['tier']=tier;z['dimension']=dim;z['marker']=label
                    z['community_function_TPM_pct']=100*z.TPM_ge5/z.TPM_ge5.sum() if z.TPM_ge5.sum()>0 else np.nan
                    results.append(z.reset_index())
    table=pd.concat(results,ignore_index=True)
    write(pd.concat(memberships,ignore_index=True),out/'diagnostic_CDS_membership.tsv')
    write(table,out/'all_MAG_transporter_expression.tsv')
    community=table.groupby(['tier','dimension','marker','sample']).agg(carrier_MAGs=('target_CDS',lambda v:(v>0).sum()),transcribing_MAGs=('CDS_ge5',lambda v:(v>0).sum()),CDS_ge5=('CDS_ge5','sum'),TPM=('TPM','sum'),TPM_ge5=('TPM_ge5','sum')).reset_index()
    write(community,out/'community_transporter_expression.tsv')
    # Preserve original MAG-wide and local completeness; co-detection requires a distinct
    # >=5-fragment CDS for every required role, not merely one hit per role.
    defs=read(P/'source/transport_system_definitions.tsv'); required=defs.groupby('system').role.agg(list).to_dict()
    groups={k:d for k,d in e.groupby(['MAG','system'])}; rows=[]
    for st in states.itertuples(index=False):
        d=groups.get((st.MAG,st.system))
        for s in S:
            sets=[set() if d is None else set(d.loc[(d.role==i)&(d[s]>=5),'gene']) for i in required[st.system]]
            co=match(sets);loc=bool(local_possible(sets)) if co else False
            assert not co or st.all_roles_distinct
            assert not loc or st.local_cluster
            rows.append(dict(MAG=st.MAG,system=st.system,sample=s,roles_required=st.roles_required,roles_with_CDS_ge5=sum(bool(t) for t in sets),all_roles_distinct_ge5=co,local_all_roles_ge5=loc))
    write(pd.DataFrame(rows),out/'system_role_codetection.tsv')
    # Single KO POT: report intact vs partial as a separate ORF-quality sensitivity tier.
    # No sequence-supported substrate assignment is inferred from ORF completeness.
    pot=e[e.system.eq('POT')].drop_duplicates('gene').copy()
    if 'partial' in pot:
        write(pot,out/'POT_PTR_expression.tsv')
    return table

def main():
    a=argparse.ArgumentParser();a.add_argument('--revision',type=Path,default=Path.cwd());a.add_argument('--faa',type=Path);args=a.parse_args();rev=args.revision.resolve()
    count=rev/'RNA_stage4_QC/results/strand_2.tsv';faa=args.faa or rev.parent/'methylo/pmmo/all_MAGs.faa'
    assert sha(count)==EXPECTED_SHA,'Count matrix differs from accepted stage-4b reference'
    assert sha(faa)==PROTEOME_SHA,'Proteome differs from stage-7b reference'
    hits=read(P/'source/transport_KO_hits.tsv'); reg=read(P/'transporter_gene_registry.tsv');states=read(P/'system_genomic_status.tsv');mag=read(P/'MAG_expression.tsv');c1=read(P/'C1_expression_reference.tsv');old=read(P/'overlap_reference.tsv')
    assert hits.gene.nunique()==7094 and len(hits)==8491 and reg.gene.nunique()==6906 and len(reg)==9279
    assert len(states)==7345 and len(old)==1 and old.gene.is_unique
    out=P/'results';out.mkdir(exist_ok=False)
    x=quantify(count,set(hits.gene),mag,c1)
    chk=old.merge(x,on=KEYS,validate='1:1',suffixes=('_ref',''));assert len(chk)==len(old)
    for s in S:
        assert chk[s].eq(chk[s+'_ref']).all()
        np.testing.assert_allclose(chk[s+'_TPM'],chk[s+'_TPM_ref'],rtol=1e-8,atol=1e-8)
    x=protein_check(x,faa,out);write(x,out/'distinct_CDS_expression.tsv')
    write(hits.merge(x,on=['MAG','gene'],validate='m:1'),out/'KO_gene_expression.tsv')
    e=reg.merge(x,on=['MAG','gene'],validate='m:1');assert len(e)==len(reg);write(e,out/'transporter_role_expression.tsv')
    summarize(e,mag,states,out)
    write(pd.DataFrame([{'file':str(f),'sha256':sha(f)} for f in [count,faa,P/'transporter_gene_registry.tsv',P/'system_genomic_status.tsv',P/'source/transport_KO_hits.tsv',P/'overlap_reference.tsv']]),out/'input_SHA256.tsv')
    print('PASS: exact accepted count matrix and proteome, 565 MAG TPMs, 628 C1 CDS, overlap reference, all 7094 transporter CDS and protein coordinates.')
if __name__=='__main__':main()
