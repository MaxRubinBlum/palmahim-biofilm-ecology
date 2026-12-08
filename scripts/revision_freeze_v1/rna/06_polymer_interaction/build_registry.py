#!/usr/bin/env python3
"""Build exact-ID polymer and predicted system registries from archived annotations."""
import argparse, csv, io, zipfile, hashlib, collections
from pathlib import Path
import pandas as pd

def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1<<20),b''): h.update(b)
    return h.hexdigest()

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('inputs',type=Path); ap.add_argument('stage5',type=Path); ap.add_argument('out',type=Path); a=ap.parse_args(); out=a.out; out.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(a.stage5) as b:
        for name in ['MAG_expression_reference.tsv','C1_expression_reference.tsv']:
            f=next(n for n in b.namelist() if n.endswith('/'+name) or n==name)
            (out/name).write_bytes(b.read(f))
    mag=pd.read_csv(out/'MAG_expression_reference.tsv',sep='\t'); assert len(mag)==565 and mag.MAG.is_unique
    with zipfile.ZipFile(a.inputs) as z:
        assert z.testzip() is None
        f=next(n for n in z.namelist() if n.endswith('/Polymer_localization_checkpoint.zip'))
        with zipfile.ZipFile(io.BytesIO(z.read(f))) as p:
            assert p.testzip() is None
            polymer=pd.read_csv(p.open('results/gene_localization.tsv.gz'),sep='\t',compression='gzip',dtype={'partial_flag':str})
            locmag=pd.read_csv(p.open('results/MAG_localization_summary.tsv'),sep='\t')
            (out/'polymer_source_README.md').write_bytes(p.read('README.md'))
        assert polymer.gene.is_unique and len(polymer)==37906
        assert polymer.gene.str.split('_').str[0].eq(polymer.MAG).all()
        chk=locmag[['MAG','original_guild','guild','Domain']].merge(mag[['MAG','Ecological_guild']],on='MAG',validate='1:1')
        assert len(chk)==565 and chk.original_guild.eq(chk.Ecological_guild).all()
        chk.to_csv(out/'guild_reference.tsv',sep='\t',index=False)
        assert polymer.merge(chk,on='MAG',suffixes=('','_ref'),validate='m:1').eval('original_guild == original_guild_ref and guild == guild_ref').all()
        polymer.to_csv(out/'polymer_registry.tsv.gz',sep='\t',index=False,compression='gzip')
        rows=[]; counts=[]; groups=collections.defaultdict(set)
        for n in sorted(z.namelist()):
            if not n.endswith('/all_systems.tsv'):continue
            _,_,tool,d,_=n.split('/'); mid=d.split('_')[0]; groups[tool].add(mid)
            assert mid in set(mag.MAG)
            lines=[l for l in z.read(n).decode().splitlines() if l.strip() and not l.startswith('#')]
            stats=collections.Counter(); repeated=0
            if lines:
                for r in csv.DictReader(lines,delimiter='\t'):
                    if r['hit_id']=='hit_id': repeated+=1; continue
                    assert r['replicon']==mid and r['hit_id'].split('_')[0]==mid
                    assert r['hit_status'] in {'mandatory','accessory','neutral','forbidden'}
                    stats[r['hit_status']]+=1
                    # CAS not integrated; neutral and forbidden are not positive machinery evidence.
                    if tool=='CAS' or r['hit_status'] not in {'mandatory','accessory'}:continue
                    rows.append(dict(MAG=mid,gene=r['hit_id'],tool=tool,source_file=n,system=r['model_fqn'].split('/')[-1],**{k:r[k] for k in ['model_fqn','sys_id','sys_wholeness','gene_name','hit_gene_ref','hit_status','hit_seq_len','hit_i_eval','hit_score','hit_profile_cov','hit_seq_cov','used_in']}))
            counts.append(dict(tool=tool,MAG=mid,file=n,repeated_headers=repeated,**{s:stats[s] for s in ['mandatory','accessory','neutral','forbidden']}))
        assert set(groups)=={'TXSS','TFF','CONJ','CAS'} and all(v==set(mag.MAG) for v in groups.values())
    m=pd.DataFrame(rows).drop_duplicates(); assert m.groupby('gene').hit_seq_len.nunique().max()==1
    m.to_csv(out/'system_registry.tsv.gz',sep='\t',index=False,compression='gzip')
    pd.DataFrame(counts).to_csv(out/'system_input_audit.tsv',sep='\t',index=False)
    print('Polymer proteins',len(polymer),'eligible',int(polymer.analysis_eligible.sum()),'strict extracellular',int((polymer.strict_extracellular&polymer.analysis_eligible).sum()))
    print('System evidence rows',len(m),'distinct CDS',m.gene.nunique())
    print(m.groupby(['tool','system']).agg(CDS=('gene','nunique'),MAGs=('MAG','nunique')).to_string())
    pd.DataFrame([{'source':f.name,'sha256':sha(f)} for f in [a.inputs,a.stage5]]).to_csv(out/'source_SHA256.tsv',sep='\t',index=False)
if __name__=='__main__':main()
