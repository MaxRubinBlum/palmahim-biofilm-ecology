#!/usr/bin/env python3
"""Collect previously completed gene-level evidence, without new annotation searches."""
from pathlib import Path
import argparse, hashlib, tarfile, zipfile, shutil
p=argparse.ArgumentParser();p.add_argument('--revision',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();root=a.revision.resolve();out=a.out.resolve();out.mkdir(parents=True,exist_ok=True)
requested={'DsrAB_paired_phylogenetic_evidence.tsv','Dsr_query_phylogenetic_evidence.tsv','MAG_Dsr_validated.tsv','SoeABC_cluster_evidence.tsv','Fcc_Sqr_domain_evidence.tsv','MAG_sulfur_validated.tsv','Focal_pathway_marker_review.tsv','Focal_combined_gene_evidence.tsv','Focal_new_gene_evidence.tsv','MAG_metabolic_traits_final.tsv','MAG_ecological_traits_compact.tsv'}
seen={};rows=[]
def save(name,source,content):
    digest=hashlib.sha256(content).hexdigest();key=(name,digest)
    if key not in seen:
        folder=out/digest[:12];folder.mkdir(exist_ok=True);path=folder/name;path.write_bytes(content);seen[key]=str(path.relative_to(out))
    rows.append((name,source,digest,seen[key]))
for f in root.rglob('*'):
    if not f.is_file() or out in f.parents:continue
    if f.name in requested or f.name in {n+'.gz' for n in requested}:save(f.name,str(f.relative_to(root)),f.read_bytes())
    elif f.name.endswith(('.tar.gz','.tgz','.zip','.tar')) and any(k in f.name.lower() for k in ('dsr','sulfur','carbon','metabolic','focal')) and not f.name.startswith('RNA_'):
        try:
            if f.name.endswith('.zip'):
                with zipfile.ZipFile(f) as z:
                    for n in z.namelist():
                        if Path(n).name in requested:save(Path(n).name,f'{f.relative_to(root)}::{n}',z.read(n))
            else:
                with tarfile.open(f) as z:
                    for m in z:
                        if m.isfile() and Path(m.name).name in requested:save(Path(m.name).name,f'{f.relative_to(root)}::{m.name}',z.extractfile(m).read())
        except (OSError,tarfile.TarError,zipfile.BadZipFile) as e:print('Archive read error:',f,e)
with (out/'manifest.tsv').open('w') as h:
    h.write('name\tsource\tsha256\tcollected_file\n');h.writelines('\t'.join(v)+'\n' for v in rows)
missing=sorted(requested-{n.removesuffix('.gz') for n,d in seen});(out/'missing.txt').write_text('\n'.join(missing)+'\n');print('Collected',len(seen),'unique evidence files; missing:',', '.join(missing) or 'none')
