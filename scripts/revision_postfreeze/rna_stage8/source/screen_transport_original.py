from pathlib import Path
import pandas as pd, numpy as np
from collections import defaultdict
from itertools import product
ROOT=Path(__file__).resolve().parent; OUT=ROOT/'results';DATA=ROOT.parent
# Conservative exact KO screen; substrate-specific binding and permease components required.
# ATPase alternatives for selected sugar systems are shared between substrates, not specificity markers.
# SusC/SusD(RagB) neighborhood does not establish polysaccharide specificity.
systems={
'Opp':[['K15580'],['K15581'],['K15582'],['K15583'],['K10823']],
'Dpp':[['K12368'],['K12369'],['K12370'],['K12371'],['K12372']],
'Dpp_alt':[['K16199'],['K16200'],['K16201'],['K16202']],
'POT':[['K03305']],
'Mal':[['K10108'],['K10109'],['K10110'],['K10111','K10112']],
'Mus':[['K25086'],['K25087'],['K25088'],['K10112']],
'Mdx_Gan':[['K15770'],['K15771'],['K15772'],['K10111','K10112']],
'Cellobiose_ABC':[['K10240'],['K10241'],['K10242'],['K10112']],
'Chitobiose_ABC':[['K17329'],['K17330'],['K17331'],['K10112']],
'SusCD_RagAB_like':[['K21573'],['K21572']],
'LacY':[['K02532']],
'Cellobiose_PTS_EII':[['K02759'],['K02760'],['K02761']],
'Peptide_nickel_ambiguous':[['K02035'],['K02033'],['K02034'],['K02031'],['K02032']],
}
rows=[]; wanted=set(k for v in systems.values() for x in v for k in x)|{'K02784','K02785'}
for line in (DATA/'all.hits(6).txt').open():
 ko,_,hits=line.rstrip('\n').partition('\t')
 if ko in wanted:
  for g in hits.split(','):
   if g:rows.append((ko,g,g.split('_')[0]))
K=pd.DataFrame(rows,columns=['KO','gene','MAG']).drop_duplicates();K.to_csv(OUT/'transport_KO_hits.tsv',sep='\t',index=False)
D=pd.read_csv(OUT/'MAG_localization_summary.tsv',sep='\t').set_index('MAG');assert set(K.MAG)<=set(D.index)
G=pd.read_csv(OUT/'gene_localization.tsv.gz',sep='\t');R=[]
for mag in D.index:
 sub=K[K.MAG.eq(mag)]; lookup=sub.groupby('KO').gene.apply(list).to_dict()
 for name,parts in systems.items():
  sets=[set(g for ko in opts for g in lookup.get(ko,[])) for opts in parts];num=sum(bool(x) for x in sets)
  # complete: distinct proteins for every required role, no role reuse.
  def match(sets):
   owners={}
   def add(i,seen):
    for g in sorted(sets[i]):
     if g in seen:continue
     seen.add(g)
     if g not in owners or add(owners[g],seen):owners[g]=i;return True
    return False
   if all(add(i,set()) for i in sorted(range(len(sets)),key=lambda i:len(sets[i]))):
    return tuple(g for g,i in sorted(owners.items(),key=lambda t:t[1]))
   return None
  complete=match(sets) is not None if num==len(parts) else False;near=False;best=None
  if complete:
   bycontig=defaultdict(set)
   for g in set().union(*sets):bycontig[g.rsplit('_',1)[0]].add(g)
   for ct,genes in sorted(bycontig.items()):
    candidates=sorted(genes,key=lambda g:int(g.rsplit('_',1)[1]));pos=[int(g.rsplit('_',1)[1]) for g in candidates]
    for i in range(len(candidates)):
     for j in range(i,len(candidates)):
      span=pos[j]-pos[i]
      if span>len(parts)+4 or (best is not None and span>=best[0]):break
      if j-i+1<len(parts):continue
      window=set(candidates[i:j+1]);combo=match([x&window for x in sets])
      if combo is not None:best=(span,combo);near=True;break
  # for PTS record general machinery as requirement separately; EI/ HPr K084? validate separately before use.
  R.append((mag,name,num,len(parts),complete,near,best[0] if best else None,';'.join(best[1]) if best else '', ';'.join(','.join(sorted(s)) for s in sets)))
R=pd.DataFrame(R,columns=['MAG','system','roles_recovered','roles_required','all_roles_distinct','local_cluster','minimum_ORF_span_within_search_window','cluster_genes','role_gene_lists']);R=R.merge(D[['guild','Order']].reset_index(),on='MAG',validate='many_to_one');R.to_csv(OUT/'transport_system_screen.tsv',sep='\t',index=False)
S=R.groupby(['guild','system']).agg(any_hit=('roles_recovered',lambda x:(x>0).sum()),complete=('all_roles_distinct','sum'),local_cluster=('local_cluster','sum'));S.to_csv(OUT/'transport_guild_summary.tsv',sep='\t');print(S.to_string());print('MOB full');print(R[(R.guild=='Methanotroph')&R.all_roles_distinct][['MAG','system','local_cluster','cluster_genes']].to_string(index=False));
# preserve definitions
pd.DataFrame([(n,i+1,' or '.join(v)) for n,parts in systems.items() for i,v in enumerate(parts)],columns=['system','role','KO_alternatives']).to_csv(OUT/'transport_system_definitions.tsv',sep='\t',index=False)
