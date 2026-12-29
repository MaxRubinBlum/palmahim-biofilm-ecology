#!/usr/bin/env python3
"""Audit metal-coordinating residues via the unmasked MAFFT alignment.
Positions refer to AM1 XoxF1 precursor ACS39584.1, not family numbering.
Good et al. JBC (2020), PMID 32366463, PDB 6OC5/6OC6.
No substrate specificity is inferred solely from these residues.
"""
import argparse,csv,collections
from pathlib import Path
from Bio import SeqIO

def read(p):
    with open(p) as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,rows):
    with open(p,'w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)

def main():
    p=argparse.ArgumentParser();p.add_argument('stage',type=Path);p.add_argument('out',type=Path);a=p.parse_args()
    refs=read(a.stage/'inputs/reference_metadata.tsv');anchor=next(r['ref_id'] for r in refs if 'ACS39584.1' in r['accessions'].split(';'))
    aln={r.id:str(r.seq) for r in SeqIO.parse(a.stage/'results/with_fragments.aln.faa','fasta')};assert len(aln)==961
    ungapped=[i for i,b in enumerate(aln[anchor]) if b!='-'];positions=(192,276,318,320);cols=[ungapped[p-1] for p in positions];assert ''.join(aln[anchor][c] for c in cols)=='ENDD'
    assert ''.join(aln[next(r['ref_id'] for r in refs if 'ACS42169.1' in r['accessions'].split(';'))][c] for c in cols)=='ENDA'
    rows=[]
    families={r['ref_id']:r['family'] for r in refs};queries=read(a.out/'query_classification.tsv');families.update({r['Query']:r['Crown_family'] for r in queries})
    for k,s in sorted(aln.items()):
        pattern=''.join(s[c] for c in cols);fam=families[k];expected='ENDA' if fam=='MxaF' else 'ENDD' if fam.startswith('XoxF') else ''
        status='not_canonical_assignment' if not expected else 'inconsistent' if any(b!='-' and b!=e for b,e in zip(pattern,expected)) else 'not_fully_covered' if '-' in pattern else 'consistent'
        rows.append(dict(ID=k,Family=fam,Pattern=pattern,Expected=expected,Residue_QC=status,**{f'AM1_{pos}_alignment_col':c+1 for pos,c in zip(positions,cols)},**{f'AM1_{pos}_residue':s[c] for pos,c in zip(positions,cols)},**{f'AM1_{pos}_protein_pos':sum(b!='-' for b in s[:c+1]) if s[c]!='-' else '' for pos,c in zip(positions,cols)}))
    write(a.out/'residue_audit.tsv',rows);byid={r['ID']:r for r in rows}
    genes=read(a.out/'gene_classification.tsv');merged=[{**g,**{k:byid[g['Query']][k] for k in ('Pattern','Expected','Residue_QC')}} for g in genes];write(a.out/'gene_classification_residues.tsv',merged)
    print('Canonical query QC',collections.Counter((r['Family'],r['Residue_QC']) for r in rows if r['ID'].startswith('MDH_Q') and r['Expected']))
    print('Canonical reference QC',collections.Counter((r['Family'],r['Residue_QC']) for r in rows if r['ID'].startswith('MDH_REF') and r['Expected']))
    for g in merged:
        if g['Exact_MAGs']=='MAG546':print(g['Gene'],g['Pattern'],g['Residue_QC'])
if __name__=='__main__':main()
