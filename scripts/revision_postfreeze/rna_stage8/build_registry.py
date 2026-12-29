#!/usr/bin/env python3
"""Reproduce archived genomic calls; enumerate all roles compatible with a distinct-CDS assignment."""
from pathlib import Path
from collections import defaultdict
import pandas as pd
P=Path(__file__).resolve().parent
S=P/'source'
def read(p): return pd.read_csv(p,sep='\t',keep_default_na=False)
def write(d,p): d.to_csv(p,sep='\t',index=False,float_format='%.10g')
GROUP={'Opp':'Opp_Dpp','Dpp':'Opp_Dpp','Dpp_alt':'Opp_Dpp','POT':'POT_PTR',
       'Mal':'Sugar_ABC','Mus':'Sugar_ABC','Mdx_Gan':'Sugar_ABC','Cellobiose_ABC':'Sugar_ABC',
       'Chitobiose_ABC':'Sugar_ABC','SusCD_RagAB_like':'SusCD_RagAB_like','LacY':'LacY',
       'Cellobiose_PTS_EII':'Cellobiose_PTS_EII','Peptide_nickel_ambiguous':'Peptide_nickel_ambiguous'}
SHARED={'K10111','K10112'}
def match(sets):
    owners={}
    def add(i,seen):
        for g in sorted(sets[i]):
            if g in seen: continue
            seen.add(g)
            if g not in owners or add(owners[g],seen): owners[g]=i; return True
        return False
    return all(add(i,set()) for i in sorted(range(len(sets)),key=lambda i:len(sets[i])))
def possible(sets):
    if not match(sets): return set()
    return {(i,g) for i,gs in enumerate(sets) for g in gs if match([s-{g} for j,s in enumerate(sets) if j!=i])}
def local_possible(sets):
    bycontig=defaultdict(set)
    for g in set().union(*sets): bycontig[g.rsplit('_',1)[0]].add(g)
    local=set();n=len(sets)
    for gs in bycontig.values():
        ordered=sorted(gs,key=lambda g:int(g.rsplit('_',1)[1])); pos=[int(g.rsplit('_',1)[1]) for g in ordered]
        for i in range(len(ordered)):
            j=i
            while j+1<len(ordered) and pos[j+1]-pos[i]<=n+4: j+=1
            if j-i+1>=n:
                window=set(ordered[i:j+1]);local |= possible([s&window for s in sets])
    return local

def main():
    defs=read(S/'transport_system_definitions.tsv'); hits=read(S/'transport_KO_hits.tsv'); old=read(S/'transport_system_screen.tsv'); mag=read(P/'MAG_expression.tsv'); pot=read(S/'primary_producer_POT_candidates.tsv')
    assert len(mag)==565 and mag.MAG.is_unique and len(hits)==8491 and hits.gene.nunique()==7094
    assert not hits.duplicated(['KO','gene','MAG']).any() and hits.gene.str.split('_').str[0].eq(hits.MAG).all()
    assert len(old)==565*13 and not old.duplicated(['MAG','system']).any() and set(old.MAG)==set(mag.MAG)
    systems={name:[(int(r.role),r.KO_alternatives.split(' or ')) for r in d.sort_values('role').itertuples()] for name,d in defs.groupby('system')}
    assert set(systems)==set(GROUP)
    old=old.set_index(['MAG','system']); lookup=hits.groupby(['MAG','KO']).gene.agg(set).to_dict(); memberships=[]; states=[]
    primary_pot=set(pot.gene)
    for m in mag.MAG:
        for name,roles in systems.items():
            sets=[set().union(*(lookup.get((m,k),set()) for k in ks)) for _,ks in roles]
            complete=possible(sets); local=local_possible(sets) if complete else set(); o=old.loc[m,name]
            expected=[set(g for g in role.split(',') if g) for role in o.role_gene_lists.split(';')]
            assert sets==expected, (m,name,'role list mismatch')
            assert len(roles)==int(o.roles_required) and sum(bool(s) for s in sets)==int(o.roles_recovered)
            assert bool(complete)==bool(o.all_roles_distinct) and bool(local)==bool(o.local_cluster), (m,name,'state mismatch')
            old_cluster=set(o.cluster_genes.split(';'))-{''}; assert old_cluster<=set(g for _,g in local)
            states.append(dict(MAG=m,system=name,category=GROUP[name],roles_recovered=sum(bool(s) for s in sets),roles_required=len(roles),all_roles_distinct=bool(complete),local_cluster=bool(local),local_role_genes=len({g for _,g in local})))
            for i,(role,ks) in enumerate(roles):
                for k in ks:
                    for g in sorted(lookup.get((m,k),set())):
                        memberships.append(dict(MAG=m,system=name,category=GROUP[name],role=role,KO=k,gene=g,complete_role=(i,g) in complete,local_role=(i,g) in local,archived_best_cluster=g in old_cluster,diagnostic_for_summary=k not in SHARED,primary_producer_POT_candidate=g in primary_pot if name=='POT' else False))
    r=pd.DataFrame(memberships); states=pd.DataFrame(states)
    assert not r.duplicated(['MAG','system','role','KO','gene']).any()
    assert set(r.gene)<=set(hits.gene)
    write(r,P/'transporter_gene_registry.tsv');write(states,P/'system_genomic_status.tsv')
    summary=states.groupby('system').agg(MAGs_complete=('all_roles_distinct','sum'),MAGs_local=('local_cluster','sum'),MAGs_any=('roles_recovered',lambda v:(v>0).sum())).reset_index()
    write(summary,P/'genomic_summary.tsv')
    print(f'PASS: {len(states)} archived system calls and exact role lists; {len(r)} role-KO-CDS memberships, {r.gene.nunique()} distinct role CDS; {hits.gene.nunique()} unique targets including general/auxiliary hits.')
if __name__=='__main__':main()
