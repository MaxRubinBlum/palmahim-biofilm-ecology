#!/usr/bin/env python3
"""Audit EPA-ng jplace files against the original supported IQ-TREE reference-family splits.
No rooting assumption; never equate LWR with probability of enzyme activity.
Run: python classify_placements.py /path/to/MDH_placement_stage /path/to/MDH_query_tree_stage /path/to/MDH_inputs.zip output
"""
import argparse,csv,json,re,collections,zipfile
from pathlib import Path
from io import StringIO
from Bio import Phylo,SeqIO

def read(p):
    with open(p) as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,rows):
    with open(p,'w') as f:
        keys=list(dict.fromkeys(k for r in rows for k in r)); w=csv.DictWriter(f,fieldnames=keys,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
def splits(t):
    sides={}
    for c in t.find_clades(order='postorder'):
        sides[c]=frozenset([c.name]) if c.is_terminal() else frozenset().union(*(sides[x] for x in c.clades))
    all_tips=sides[t.root]; out={}
    for c,s in sides.items():
        if c is not t.root:
            out[s]=out[all_tips-s]=c
    return all_tips,out,sides

def canonical(a,b):return tuple(sorted((tuple(sorted(a)),tuple(sorted(b)))))
def sup(c):
    if c.name and '/' in c.name:return tuple(map(float,c.name.split('/')))
    return (None,c.confidence)
def support_string_strong(value,ml):
    a,b=value.split('/')
    return b!='NA' and float(b)>=95 and (not ml or (a!='NA' and float(a)>=80))

def strong(c,typ):
    a,b=sup(c);return b is not None and b>=95 and (typ=='consensus' or (a is not None and a>=80))

def analyze(placement,query,refs,kind):
    j=json.loads((placement/'results'/kind/'epa/epa_result.jplace').read_text())
    t=Phylo.read(StringIO(re.sub(r'\{(\d+)\}',r'[\1]',j['tree'])),'newick')
    tips,_,sides=splits(t); ptips,psplits,_=splits(Phylo.read(placement/'inputs'/f'{kind}.nwk','newick'))
    assert tips==ptips and set(splits(t)[1])==set(psplits),f'Placement topology mismatch: {kind}'
    otips,osplits,_=splits(Phylo.read(query/'results'/('backbone.treefile' if kind=='ml' else 'backbone.contree'),'newick'))
    groups=collections.defaultdict(set)
    for r,f in refs.items():groups[f].add(r)
    bounds={}; family_rows=[]
    for fam,ids in sorted(groups.items()):
        candidates=sorted([(s,c) for s,c in osplits.items() if s.intersection(refs)==ids],key=lambda x:len(x[0])); assert candidates
        for scope,(s,c) in [('crown',candidates[0]),('expanded',candidates[-1])]:
            pruned=s&tips;assert pruned in psplits
            bounds[(fam,scope)]=(pruned,strong(c,kind))
            family_rows.append(dict(Tree=kind,Family=fam,Scope=scope,Original_tips=len(s),Pruned_tips=len(pruned),Support='/'.join(str(v) for v in sup(c)),Strong_support=strong(c,kind)))
    edge_map={}
    for c,s in sides.items():
        if c.comment is None:continue
        edge=int(c.comment);other=tips-s;labels={}
        for (fam,scope),(b,ok) in bounds.items():
            if s==b or other==b:pos='stem'
            elif s<b or other<b:pos='interior'
            else:continue
            labels[(fam,scope)]=(pos,ok)
        edge_map[edge]=labels
    rows={};weights=[];fields=j['fields']
    for p in j['placements']:
        names=p.get('n',[v[0] for v in p.get('nm',[])])
        ps=[dict(zip(fields,x)) for x in p['p']]; total=sum(x['like_weight_ratio'] for x in ps)
        assert .9<=total<=1.000001
        for q in names:
            assert q not in rows
            mass=collections.defaultdict(float)
            for x in ps:
                edge=x['edge_num'];w=x['like_weight_ratio'];assert edge in edge_map
                for (fam,scope),(pos,ok) in edge_map[edge].items():
                    mass[(fam,scope,pos)]+=w
            r={'Reported_LWR':total,'Best_edge_LWR':max(x['like_weight_ratio'] for x in ps),'Best_edge_pendant':max(ps,key=lambda x:x['like_weight_ratio'])['pendant_length']}
            for scope in ('crown','expanded'):
                # rank by within-clade plus boundary LWR; stem counts are recorded separately and are not counted as within-clade evidence
                vals=[]
                for fam in sorted(groups):
                    interior=mass[(fam,scope,'interior')];stem=mass[(fam,scope,'stem')]
                    if interior+stem>0:
                        weights.append(dict(Tree=kind,Query=q,Family=fam,Scope=scope,Interior_LWR=interior,Stem_LWR=stem,Strong_boundary=bounds[(fam,scope)][1]))
                    vals.append((interior+stem,interior,fam,stem,bounds[(fam,scope)][1]))
                allw,interior,fam,stem,ok=max(vals);r.update({scope+'_family':fam if allw else '',scope+'_interior_LWR':interior,scope+'_stem_LWR':stem,scope+'_boundary_strong':ok if allw else False})
            rows[q]=r
    return rows,weights,family_rows

def main():
    p=argparse.ArgumentParser();p.add_argument('placement',type=Path);p.add_argument('query',type=Path);p.add_argument('crosswalk_zip',type=Path);p.add_argument('out',type=Path);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    refs={r['ref_id']:r['family'] for r in read(a.query/'inputs/reference_metadata.tsv') if r['ref_id'] in {x.id for x in SeqIO.parse(a.query/'inputs/reference_only.faa','fasta')}}; assert len(refs)==103
    ml,w1,f1=analyze(a.placement,a.query,refs,'ml');co,w2,f2=analyze(a.placement,a.query,refs,'consensus');assert set(ml)==set(co)=={x.id for x in SeqIO.parse(a.placement/'inputs/queries.faa','fasta')} and len(ml)==383
    write(a.out/'placement_family_weights.tsv',w1+w2);write(a.out/'family_boundaries.tsv',f1+f2)
    qc={r['ID']:r for file in ['backbone.qc.tsv','fragments.qc.tsv'] for r in read(a.query/'results'/file)}
    backbone={r['Query']:r for r in read(a.placement/'backbone_query_audit.tsv')};assert len(backbone)==475 and not set(backbone)&set(ml)
    summary={r['Query']:r for r in read(a.query/'inputs/MDH_query_summary.tsv')};assert set(summary)==set(backbone)|set(ml)
    out=[]
    for q in sorted(summary):
        base=dict(**summary[q],Occupancy=qc[q]['Occupancy']);occ=float(base['Occupancy']);
        if q in backbone:
            r=backbone[q];fam=r['Provisional_family'];exp=r['ML_Expanded_family'] if r['ML_Expanded_family']==r['Consensus_Expanded_family'] else ''
            status='supported_crown' if fam!='unresolved' else 'unresolved';row=dict(**base,Method='backbone',Crown_family=fam,Status=status,Expanded_affiliation=exp,**{k:v for k,v in r.items() if k not in ('Query','Provisional_family')})
        else:
            u,v=ml[q],co[q];same=u['crown_family'] and u['crown_family']==v['crown_family'];candidate=u['crown_family'] if same else '';strong_both=u['crown_boundary_strong'] and v['crown_boundary_strong'];interior=min(u['crown_interior_LWR'],v['crown_interior_LWR']);combined=min(u['crown_interior_LWR']+u['crown_stem_LWR'],v['crown_interior_LWR']+v['crown_stem_LWR']);exp=u['expanded_family'] if u['expanded_family']==v['expanded_family'] and min(u['expanded_interior_LWR']+u['expanded_stem_LWR'],v['expanded_interior_LWR']+v['expanded_stem_LWR'])>=.95 else ''
            status='low_occupancy' if occ<.3 else 'supported_crown' if same and strong_both and interior>=.95 else 'stem_or_boundary' if same and strong_both and combined>=.95 else 'unresolved'
            fam=candidate if status=='supported_crown' else 'unresolved';row=dict(**base,Method='placement',Crown_family=fam,Status=status,Expanded_affiliation=exp,**{'ML_'+k:val for k,val in u.items()},**{'Consensus_'+k:val for k,val in v.items()})
        if row['Method']=='backbone':
            expanded_ok=bool(exp) and support_string_strong(row['ML_Expanded_support'],True) and support_string_strong(row['Consensus_Expanded_support'],False)
        else:
            expanded_ok=bool(exp) and u['expanded_boundary_strong'] and v['expanded_boundary_strong'] and min(u['expanded_interior_LWR'],v['expanded_interior_LWR'])>=.95 and occ>=.3
        row['Expanded_supported_affiliation']=exp if expanded_ok else ''
        out.append(row)
    write(a.out/'query_classification.tsv',out)
    byq={r['Query']:r for r in out}
    with zipfile.ZipFile(a.crosswalk_zip) as z:genes=list(csv.DictReader(z.read('MDH_gene_crosswalk.tsv').decode().splitlines(),delimiter='\t'))
    gene_rows=[]
    for g in genes:
        if g['Query'] not in byq:continue
        r=byq[g['Query']];gene_rows.append({**g,**{k:r[k] for k in ['Occupancy','Method','Crown_family','Status','Expanded_affiliation','Expanded_supported_affiliation']}})
    write(a.out/'gene_classification.tsv',gene_rows)
    canonical={'MxaF','XoxF1','XoxF2','XoxF3','XoxF4','XoxF5'}
    def exact(g):return g['Representation']=='Exact_MAG_contig' and g['Exact_MAG_count']=='1' and g['Assignment_conflict']=='False'
    mags=[]
    for mag in sorted({g['Exact_MAGs'] for g in gene_rows if exact(g)}):
        gs=[g for g in gene_rows if exact(g) and g['Exact_MAGs']==mag];cs=[g for g in gs if g['Crown_family'] in canonical];full=[g for g in cs if g['Complete_ORF']=='True'];mags.append(dict(MAG=mag,Canonical_MDH_genes=len(cs),Complete_canonical_MDH_genes=len(full),Canonical_families=';'.join(sorted({g['Crown_family'] for g in cs})),Complete_canonical_families=';'.join(sorted({g['Crown_family'] for g in full})),Canonical_gene_IDs=';'.join(g['Gene'] for g in cs),Unresolved_genes=sum(g['Crown_family']=='unresolved' for g in gs)))
    write(a.out/'MAG_summary.tsv',mags)
    fs=[]
    for fam in sorted({r['Crown_family'] for r in out}):
        qs=[r for r in out if r['Crown_family']==fam];gs=[g for g in gene_rows if g['Crown_family']==fam];ex=[g for g in gs if exact(g)];fs.append(dict(Family=fam,Backbone_queries=sum(r['Method']=='backbone' for r in qs),Placement_queries=sum(r['Method']=='placement' for r in qs),Total_queries=len(qs),Assembly_loci=len(gs),Exact_MAG_loci=len(ex),Complete_exact_MAG_loci=sum(g['Complete_ORF']=='True' for g in ex),MAGs=len(set(g['Exact_MAGs'] for g in ex)),MAGs_with_complete_ORF=len({g['Exact_MAGs'] for g in ex if g['Complete_ORF']=='True'})))
    write(a.out/'family_summary.tsv',fs)
    print('Placement statuses:',collections.Counter(r['Status'] for r in out if r['Method']=='placement'))
    print('All statuses:',collections.Counter(r['Status'] for r in out));print('Gene copies:',len(gene_rows),'canonical:',sum(g['Crown_family'] in canonical for g in gene_rows)); print('Canonical MAGs',sum(m['Canonical_MDH_genes']>0 for m in mags),'complete',sum(m['Complete_canonical_MDH_genes']>0 for m in mags)); print('MAG546',[g for g in gene_rows if g['Exact_MAGs']=='MAG546'])
if __name__=='__main__':main()
