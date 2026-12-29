#!/usr/bin/env python3
"""Extract experimentally grounded anchors from the original DiSCo controls."""
import sys
from pathlib import Path
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
d,out=map(Path,sys.argv[1:])
records={}
for organism in ['A.vinosum','D.vulgaris']:
    records[organism]=SeqIO.to_dict(SeqIO.parse(d/'example_files/input'/f'{organism}.faa','fasta'))
for sub,ids in {'A':['WP_012970464.1','YP_009626.1'],'B':['WP_012970465.1','YP_009627.1']}.items():
    seqs=[]
    for organism,accession,kind in zip(['A.vinosum','D.vulgaris'],ids,['oxidative','reductive']):
        rec=records[organism][accession]
        seqs.append(SeqRecord(rec.seq,id=f'Dsr{sub}_CONTROL_{kind}_{accession}',description=organism))
    SeqIO.write(seqs,out/f'Dsr{sub}.controls.faa','fasta')
