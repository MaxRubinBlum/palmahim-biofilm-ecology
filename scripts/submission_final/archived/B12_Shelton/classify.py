#!/usr/bin/env python3
"""Shelton-inspired KO crosswalk (2019 dissertation Tables 3-4); not original IMG implementation."""
import argparse, zipfile, collections, math
from pathlib import Path
import pandas as pd
p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();a.out.mkdir(exist_ok=True,parents=True)
with zipfile.ZipFile(a.root/'B12_CobC_context_audit.zip') as z:D=pd.read_csv(z.open('B12_context_MAG_profiles.tsv'),sep='\t').set_index('MAG')
with zipfile.ZipFile(a.root/'Supplementary_Tables.zip') as z:S=pd.read_excel(z.open('Supplementary_Table_S3_ATLAS_Summary.xlsx')).set_index('MAG')
A=S.filter(like=' relative abundance (%)');A.columns=[x.split()[0] for x in A];assert A.shape==(565,19) and set(A.index)==set(D.index) and (A.sum()-100).abs().max()<1e-6
# Semicolon = OR; plus = AND. count reactions, not genes. Chelatase requires all three subunits.
rules={
'ALA':'K00643;K02492+K01845','HemB':'K01698','HemC':'K01749','HemD':'K01719;K13542;K13543','Uro_methyl':'K02302;K02303;K13542;K13543',
'precorrin_dehydro':'K02302;K02304;K24866','early_chelatase':'K02190;K03795;K22011','CbiL':'K03394','CobI':'K03394;K13540','CbiH':'K05934;K13541;K21479','CobJ':'K05934;K13540;K13541','CobG':'K02229','CbiF_CobM':'K05936','CbiG':'K02189;K13541','CbiD':'K02188','CobF':'K02228','CbiJ_CobK':'K05895','CbiT':'K02191;K00595','CbiE':'K03399;K00595','CobL':'K00595','CbiC_CobH':'K06042','CbiA_CobB':'K02224','late_chelatase':'K02230+K09882+K09883',
'adenosylation':'K00798;K19221','CbiP_CobQ':'K02232','CbiB_CobD':'K02225;K02227','Cbi_kinase':'K02231','Cbi_activation':'K02231;K19712','lower_ligand_activation':'K00768','phosphatase':'K02226;K22316','CobS_CobV':'K02233'}
opts={k:[set(v.split('+')) for v in s.split(';')] for k,s in rules.items()};wanted=set.union(*(x for v in opts.values() for x in v));hits=collections.defaultdict(set)
with open(a.root/'all.hits(6).txt') as f:
 for l in f:
  k,_,g=l.rstrip('\n').partition('\t')
  if k in wanted and g:
   for gene in g.split(','):hits[gene.split('_')[0]].add(k)
R=pd.DataFrame({k:[any(v<=hits[m] for v in vv) for m in D.index] for k,vv in opts.items()},index=D.index)
pre=['ALA','HemB','HemC','HemD','Uro_methyl']; anaer=['precorrin_dehydro','early_chelatase','CbiL','CbiH','CbiF_CobM','CbiG','CbiD','CbiJ_CobK','CbiT','CbiE','CbiC_CobH','CbiA_CobB']; aer=['CobI','CobG','CobJ','CbiF_CobM','CobF','CbiJ_CobK','CobL','CbiC_CobH','CbiA_CobB','late_chelatase'];late=['CbiP_CobQ','CbiB_CobD','Cbi_kinase','Cbi_activation','lower_ligand_activation','phosphatase','CobS_CobV'];assert len(pre+anaer+['adenosylation']+late)==25 and len(pre+aer+['adenosylation']+late)==23
cats=['Very likely producer','Likely producer','Possible producer','Tetrapyrrole precursor salvage candidate','Cobinamide salvage candidate','Likely non-producer','Very likely non-producer']
def evaluate(r):
 c=pd.DataFrame({'L_I':r.CbiL|r.CobI,'H_J':r.CbiH|r.CobJ,'F_M':r.CbiF_CobM,'GD_F':(r.CbiG&r.CbiD)|r.CobF,'J_K':r.CbiJ_CobK,'ET_L':(r.CbiE&r.CbiT)|r.CobL,'C_H':r.CbiC_CobH,'A_B':r.CbiA_CobB,'chelatase':r.early_chelatase|r.late_chelatase})
 o=pd.DataFrame({'precursor5':r[pre].sum(axis=1),'corrin9':c.sum(axis=1),'late7':r[late].sum(axis=1),'anaerobic25':r[pre+anaer+['adenosylation']+late].sum(axis=1),'aerobic23':r[pre+aer+['adenosylation']+late].sum(axis=1),'ALA':r.ALA})
 def cl(x):
  p,c,l,n,b,ala=x.precursor5,x.corrin9,x.late7,x.anaerobic25,x.aerobic23,x.ALA
  if n==25 or b==23:return cats[0]
  if p>=4 and (n>=23 or b>=21):return cats[1]
  if (c>=6 and (n>=18 or b>=16)) or p+c+l>=16:return cats[2]
  if not ala and c>=5 and (n>=18 or b>=16 or c+l>=14):return cats[3]
  if l>=5:return cats[4]
  if c<=5:return cats[6]
  return cats[5]
 o['category']=o.apply(cl,axis=1);return o
# sensitivity: independent CobG including N-terminal CobZ candidate, contextual CobC, each recorded separately.
R2=R.copy();R2['CobG'] |= D.TIGR02435.astype(bool) | D.TIGR02485.astype(bool);R2['phosphatase'] |= D.context_candidate.astype(bool)
O=evaluate(R);E=evaluate(R2);hq=(S['Completeness (%)']>=90)&(S['Contamination (%)']<=5)
results=D[['Domain','Phylum','Order','Genus','Completeness (%)','Contamination (%)','marker3','de_novo_module_complete','MetH_or_NrdJ','context_candidate']].join(R.add_prefix('KO_')).join(O.drop(columns='ALA').add_prefix('KO_')).join(E.add_prefix('expanded_'),rsuffix='_score')
# R and O both include ALA; remove overlapping field from O before join above if needed
results.to_csv(a.out/'MAG_Shelton_KO_classification.tsv',sep='\t')
pd.DataFrame(list(rules.items()),columns=['reaction','KO_rule']).to_csv(a.out/'reaction_crosswalk.tsv',sep='\t',index=False)
summary=[];profiles=[]
for tier,t in [('KO',O),('expanded_context',E)]:
 M=pd.get_dummies(t.category).reindex(columns=cats,fill_value=0).astype(int);assert (M.sum(axis=1)==1).all();W=A.T@M.loc[A.index];assert (W.sum(axis=1)-100).abs().max()<1e-6
 for cat in cats:
  summary.append(dict(tier=tier,category=cat,MAGs=int(M[cat].sum()),HQ_MAGs=int(M.loc[hq,cat].sum()),mean_pct=W[cat].mean(),HQ_mean_pct=(100*(A.loc[hq].T@M.loc[hq,cat])/A.loc[hq].sum()).mean()))
 W.insert(0,'tier',tier);profiles.append(W)
pd.DataFrame(summary).to_csv(a.out/'classification_summary.tsv',sep='\t',index=False);pd.concat(profiles).to_csv(a.out/'sample_profiles.tsv',sep='\t',index_label='sample');pd.crosstab(O.category,E.category).to_csv(a.out/'classification_transitions.tsv',sep='\t')
print(pd.DataFrame(summary).to_string(index=False));print('domains',D.Domain.value_counts().to_dict());print(results.loc[['MAG100','MAG124'],['KO_precursor5','KO_corrin9','KO_late7','KO_anaerobic25','KO_aerobic23','KO_category','expanded_category']].to_string());print('changed',sum(O.category!=E.category));print('producer all markers',pd.crosstab(O.category,D.marker3));print('users without producers', (A.T@(D.MetH_or_NrdJ.astype(bool)&~O.category.isin(cats[:3])).loc[A.index].astype(int)).mean())
meta=pd.read_csv(a.root/'B12_baseline_sample_abundance.tsv',sep='\t').set_index('sample').habitat
assert set(meta.index)==set(A.columns)
bac=D.Domain.eq('Bacteria');rows=[];hp=[]
for tier,t in [('KO',O),('expanded_context',E)]:
 M=pd.get_dummies(t.category).reindex(columns=cats,fill_value=0).astype(int);M.loc[~bac,:]=0;M['Archaea — separate']=~bac
 W=A.T@M.loc[A.index].astype(int);W['All producer tiers']=W[cats[:3]].sum(axis=1);W['Use markers without producer classification']=A.T@(bac&D.MetH_or_NrdJ.astype(bool)&~t.category.isin(cats[:3])).loc[A.index].astype(int)
 W['habitat']=meta;W['tier']=tier;hp.append(W.groupby(['tier','habitat']).mean());
 for cat in cats+['Archaea — separate']:
  v=M[cat].astype(bool);rows.append(dict(tier=tier,category=cat,MAGs=int(v.sum()),HQ_MAGs=int((v&hq).sum()),mean_pct=W[cat].mean(),bacterial_normalized_pct=(100*W[cat]/(100-W['Archaea — separate'])).mean() if cat in cats else float('nan')))
 print(tier,'bacterial producers',int((bac&t.category.isin(cats[:3])).sum()),'mean pct',W['All producer tiers'].mean(),'users not prod',W['Use markers without producer classification'].mean());print(W.groupby('habitat')[['All producer tiers','Cobinamide salvage candidate','Use markers without producer classification','Archaea — separate']].mean().to_string())
pd.DataFrame(rows).to_csv(a.out/'bacterial_primary_summary.tsv',sep='\t',index=False);pd.concat(hp).to_csv(a.out/'bacterial_habitat_profiles.tsv',sep='\t')
