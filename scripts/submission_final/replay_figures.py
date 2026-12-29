#!/usr/bin/env python3
"""Re-render numeric figure panels from final Source Data with archived recipes.
Manual layout/graphics edits are not claimed to be byte-identical."""
import argparse, os, shutil, subprocess, sys, tempfile
from pathlib import Path
import pandas as pd
from verify_submission import unpack, records, require, sha
P=Path(__file__).absolute().parent
ROOT=P.parent
OLD=ROOT/'revision_postfreeze'
ARCH=P/'archived'

def copy_inputs(src,dest):
    shutil.copytree(src,dest,dirs_exist_ok=True)
def restore_shared_files(root):
    # Restore deduplicated paths only inside the temporary extracted source tree.
    table=root/'shared_files.tsv'
    require(table.is_file(),'Missing shared file index')
    registered={r['path']:r for r in records(root/'manifest.tsv')}
    for row in records(table):
        alias=Path(row['supplementary_path']);canonical=Path(row['canonical_path'])
        for p in (alias,canonical):
            require(not p.is_absolute() and '..' not in p.parts,'Unsafe shared file path')
        require(canonical.as_posix() in registered,f'Unregistered shared file: {canonical}')
        src=root/canonical;dst=root/alias
        require(src.is_file() and sha(src)==registered[canonical.as_posix()]['sha256'],f'Shared source checksum mismatch: {canonical}')
        require(not dst.exists() or sha(dst)==sha(src),f'Conflicting shared file: {alias}')
        dst.parent.mkdir(parents=True,exist_ok=True)
        if not dst.exists():shutil.copy2(src,dst)

def run(script,folder,*args):
    dest=folder/script.name;shutil.copy2(script,dest)
    subprocess.run([sys.executable,str(dest),*map(str,args)],check=True,env={**os.environ,'MPLBACKEND':'Agg'},cwd=folder)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source-data',required=True,type=Path);p.add_argument('--out',required=True,type=Path);p.add_argument('--only',nargs='+',choices=['F2','F3','F6F7','S3','S6','S7S8','S9S11','S12S15']);a=p.parse_args();o=a.out.resolve();o.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        s=Path(tmp)/'source';unpack(a.source_data,s);restore_shared_files(s)
        tasks={
        'F2':(OLD/'figure2/plot_figures.py','Figure_2',True),
        'F3':(OLD/'carbon_interpretation_v2/Figure3/plot_figure3.py','Figure_3',True),
        'S6':(ARCH/'CAJXQU01/plot_S6.py','Supplementary_Figure_S6',False),
        'S9S11':(ARCH/'marker_figures/plot_figures.py','Supplementary_Figures_S9_S11',True),
        'S12S15':(OLD/'supplementary_expression_stage9/plot_figures.py','Supplementary_Figures_S12_S15',False)}
        for key in (a.only or ['F2','F3','F6F7','S3','S6','S7S8','S9S11','S12S15']):
            dest=o/key;dest.mkdir(exist_ok=True);print('Rendering',key,flush=True)
            if key=='F6F7':
                for n in (6,7):copy_inputs(s/f'Figure_{n}',dest)
                run(OLD/'figures6_7_Nar_reconciled/plot_figures.py',dest)
            elif key=='S3':
                subprocess.run([sys.executable,str(P/'plot_s3_from_source.py'),'--source',str(s/'Supplementary_Figure_S3'),'--out',str(dest)],check=True,env={**os.environ,'MPLBACKEND':'Agg'})
            elif key=='S7S8':
                subprocess.run([sys.executable,str(P/'plot_vitamins_from_source.py'),'--source',str(s),'--out',str(dest)],check=True,env={**os.environ,'MPLBACKEND':'Agg'})
            else:
                script,sub,nested=tasks[key];copy_inputs(s/sub,dest/'source_data' if nested else dest);run(script,dest)
                if key=='S9S11':run(ARCH/'marker_figures/marker_diversity_figures.py',dest)
                if key=='F3':
                    for file in ('taxon_trait_links.tsv','trait_summary.tsv'):
                        pd.testing.assert_frame_equal(pd.read_csv(s/sub/file,sep='\t'),pd.read_csv(dest/'source_data'/file,sep='\t'),check_exact=False,rtol=1e-10,atol=1e-12)
            print('PASS',key,flush=True)
if __name__=='__main__':main()
