#!/usr/bin/env python3
"""Join original CuMMO/MAG guild review with MDH results; extract MAG546 candidate HMM evidence. No guild changes."""
import sys,zipfile,tarfile,pandas as pd
from pathlib import Path
out=Path(sys.argv[1]);cummo=sys.argv[2];catalogue=sys.argv[3]
m=pd.read_csv(out/'MAG_summary.tsv',sep='\t')
with zipfile.ZipFile(cummo) as z:r=pd.read_csv(z.open('MAG_guild_review.tsv'),sep='\t')
a=r.merge(m,on='MAG',how='left',validate='one_to_one');assert len(a)==565
for c in ['Canonical_MDH_genes','Complete_canonical_MDH_genes','Unresolved_genes']:a[c]=a[c].fillna(0).astype(int)
a.to_csv(out/'MAG_CuMMO_MDH_review.tsv',sep='\t',index=False)
with tarfile.open(catalogue) as t:
    h=pd.read_csv(t.extractfile('catalogue/all_candidate_hits.tsv.gz'),sep='\t',compression='gzip',low_memory=False)
    m=pd.concat([pd.read_csv(t.extractfile(f),sep='\t') for f in ['hmms/functional_HMM_manifest.tsv','complementary/hmms/functional_HMM_manifest.tsv']])
pattern='formaldehyde|formate dehydrogenase|hexulose|methanopterin|methenyl|methylene|methanol dehydrogenase|serine hydroxymethyl|phospho-3-hexulo|formyltransferase|formyl-methanofuran|glutathione|formylglutathione'
c=m[m.Annotation.str.contains(pattern,case=False,na=False)][['Model','Annotation']].drop_duplicates();s=h[(h.Exact_MAGs=='MAG546') & h.Model.isin(c.Model)]
s.to_csv(out/'MAG546_C1_candidate_hits.tsv',sep='\t',index=False)
near=h[((h.Contig=='PM39_1283')&(h.Gene_number.between(15,31)))|((h.Contig=='PM39_6916')&(h.Gene_number.between(6,22)))]
near.to_csv(out/'MAG546_MDH_nearby_panel_hits.tsv',sep='\t',index=False)
