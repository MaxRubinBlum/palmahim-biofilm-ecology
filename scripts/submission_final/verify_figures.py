#!/usr/bin/env python3
"""Check the exact submitted figure exports and optionally their clean Word embeddings."""
import argparse, csv, hashlib, json, zipfile
from pathlib import Path
from verify_submission import require,sha

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--figures',required=True,type=Path,help='03_Figures directory from the submission')
    p.add_argument('--metadata',type=Path,default=Path(__file__).resolve().parents[2]/'provenance/submission_final')
    p.add_argument('--main-docx',type=Path);p.add_argument('--supplement-docx',type=Path)
    p.add_argument('--report',type=Path)
    a=p.parse_args()
    with (a.metadata/'figure_checksums.tsv').open(newline='') as f:rows=list(csv.DictReader(f,delimiter='\t'))
    expected={r['path'] for r in rows}
    require(len(expected)==len(rows)==63,'Expected 63 distinct figure exports')
    require(expected=={x.relative_to(a.figures).as_posix() for x in a.figures.rglob('*') if x.is_file()},'Figure inventory differs')
    for r in rows:
        path=a.figures/r['path']
        require(path.stat().st_size==int(r['bytes']) and sha(path)==r['sha256'],f'Figure mismatch: {path}')
    result={'figure_exports':len(rows),'status':'PASS'}
    for folder,n,doc in [('Main_Figures',7,a.main_docx),('Supplementary_Figures',15,a.supplement_docx)]:
        raster=[r for r in rows if r['path'].startswith(folder+'/') and Path(r['path']).suffix.lower() in ('.png','.jpg','.jpeg')]
        require(len(raster)==n,f'Expected {n} raster figures in {folder}')
        result[folder]=n
        if doc:
            with zipfile.ZipFile(doc) as z:
                hashes={hashlib.sha256(z.read(x)).hexdigest() for x in z.namelist() if x.startswith('word/media/')}
            require(all(r['sha256'] in hashes for r in raster),f'Embedded raster figure mismatch in {doc}')
            result[folder+'_embedded_rasters']=n
    text=json.dumps(result,indent=2,sort_keys=True)+'\n';print(text,end='')
    if a.report:
        a.report.parent.mkdir(parents=True,exist_ok=True);a.report.write_text(text)

if __name__=='__main__':main()
