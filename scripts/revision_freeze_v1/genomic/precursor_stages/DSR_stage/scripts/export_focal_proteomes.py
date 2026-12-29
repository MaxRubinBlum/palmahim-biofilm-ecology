#!/usr/bin/env python3
"""Export original assembly ORFs on exact MAG-linked contigs, only for Dsr focal MAGs."""
import argparse, pathlib, gzip, csv, re, hashlib, collections
import pandas as pd
P=pathlib.Path
p=argparse.ArgumentParser();p.add_argument('--base',type=P,required=True);p.add_argument('--out',type=P,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
root=P(__file__).resolve().parent.parent;focus=set((root/'results/focal_MAGs.txt').read_text().split());assert len(focus)==113
rev=a.base/'revision';mp=rev/'contig_mapping/exact_MAG_assembly_matches.tsv.gz'
x=pd.read_csv(mp,sep='\t',dtype=str);maps=x.groupby('Assembly_contig').MAG.agg(lambda z: sorted(set(z)));exact={k:v[0] for k,v in maps.items() if len(v)==1 and v[0] in focus}
old=pd.concat([pd.read_csv(root/f'results/Dsr{k}_gene_crosswalk.tsv',sep='\t') for k in ['A','B']]).set_index('Gene');assert old.index.is_unique
assert all(old.Contig.map(exact)==old.Exact_MAGs)
seen=set();found=set();counts=collections.Counter();paths=[]
def fasta(path):
    with path.open() as f:
        name=None;parts=[]
        for l in f:
            if l.startswith('>'):
                if name is not None:yield name,''.join(parts)
                name=l[1:].strip();parts=[]
            else:parts.append(l.strip())
        if name is not None:yield name,''.join(parts)
def hashfile(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
with (a.out/'focal_proteins.faa').open('w') as o,gzip.open(a.out/'focal_ORF_metadata.tsv.gz','wt') as mf:
    w=csv.writer(mf,delimiter='\t');w.writerow(['Gene','Contig','MAG','Prodigal_partial','Protein_length'])
    for sample in 'Bio1 Bio2 Bio3 Bio4 Bio6 Bio7 Bio8 Bio9 PM27 PM28 PM29 PM30 PM39 EGGPM35 EGGPM36 PBB PBT CrabPM21 AnemPM22'.split():
        path=rev/'rps3/genes'/f'{sample}.faa';assert path.is_file(),path
        paths.append((str(path),hashfile(path)))
        for title,s in fasta(path):
            gene=title.split()[0];c=gene.rsplit('_',1)[0]
            if c not in exact:continue
            assert gene not in seen,gene;seen.add(gene);s=s.rstrip('*');partial=re.search(r'(?:^|[;\s])partial=([01]{2})(?:;|\s|$)',title);assert partial,title
            if gene in old.index:
                assert len(s)==old.loc[gene,'Sequence_length'] and hashlib.sha256(s.encode()).hexdigest()==old.loc[gene,'Sequence_SHA256'],gene;found.add(gene)
            counts[exact[c]]+=1;w.writerow([gene,c,exact[c],partial.group(1),len(s)]);o.write(f'>{gene}\n{s}\n')
assert found==set(old.index),f'Missing {len(set(old.index)-found)} original Dsr genes';assert set(counts)==focus
pd.DataFrame(sorted(counts.items()),columns=['MAG','Proteins']).to_csv(a.out/'focal_protein_counts.tsv',sep='\t',index=False)
pd.DataFrame(paths+[(str(mp),hashfile(mp))],columns=['File','SHA256']).to_csv(a.out/'focal_source_SHA256.tsv',sep='\t',index=False)
print(f'{sum(counts.values())} proteins from {len(counts)} focal MAGs, all {len(found)} original Dsr ORFs verified')
