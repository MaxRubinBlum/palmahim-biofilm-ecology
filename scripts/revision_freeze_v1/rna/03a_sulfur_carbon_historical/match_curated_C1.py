#!/usr/bin/env python3
"""Link archived assembly proteins to original Prodigal MAG proteins.
Only exact amino-acid matches within the independently established exact MAG and
same contig length are assigned; ambiguous and unmatched loci remain unresolved.
No nearest-neighbor or KO-only rescue. SHA-256 ignores one or more terminal '*'.
"""
import argparse,csv,hashlib,re
from collections import defaultdict,Counter
from pathlib import Path

def records(path):
    header=None; parts=[]
    with open(path) as h:
        for l in h:
            if l.startswith('>'):
                if header is not None: yield header,''.join(parts).upper().rstrip('*')
                header=l[1:].strip();parts=[]
            else:
                if header is None and l.strip():raise ValueError('FASTA sequence before header')
                parts.append(l.strip())
        if header is not None:yield header,''.join(parts).upper().rstrip('*')

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--faa',required=True);p.add_argument('--contigs',required=True);p.add_argument('--registry',required=True);p.add_argument('--out',required=True);p.add_argument('--expected-cds',type=int,default=1954679);p.add_argument('--expected-mags',type=int,default=565);p.add_argument('--expected-contigs',type=int,default=142924);a=p.parse_args()
    with open(a.registry) as h:rows=list(csv.DictReader(h,delimiter='\t'))
    target={}; wanted=defaultdict(set)
    for r in rows:
        assert r['input_ready']=='True',r
        k=(r['MAG'],r['assembly_gene']);meta=(int(float(r['assembly_contig_length'])),int(float(r['sequence_length'])),r['sequence_sha256'])
        if k in target:assert target[k]==meta,k
        target[k]=meta;wanted[(k[0],meta[1])].add(meta[2])
    contigs={}
    with open(a.contigs) as h:
        for l in h:
            n,length=l.split();assert n not in contigs,n;contigs[n]=int(length)
    assert len(contigs)==a.expected_contigs,(len(contigs),a.expected_contigs)
    found=defaultdict(list);seen=set();mags=set()
    for header,seq in records(a.faa):
        parts=header.split(' # ');g=parts[0];assert re.fullmatch(r'MAG\d+_\d+_\d+',g),g
        assert g not in seen,g;seen.add(g);mag=g.split('_')[0];mags.add(mag)
        contig=g.rsplit('_',1)[0];assert contig in contigs,contig
        if (mag,len(seq)) not in wanted:continue
        sha=hashlib.sha256(seq.encode()).hexdigest()
        if sha not in wanted[(mag,len(seq))]:continue
        start,end,strand=map(int,parts[1:4]);assert 1<=start<=end<=contigs[contig] and strand in (-1,1),g
        found[(mag,len(seq),sha)].append((g,contig,contigs[contig],start,end,'+' if strand==1 else '-'))
    assert len(seen)==a.expected_cds,(len(seen),a.expected_cds);assert len(mags)==a.expected_mags,(len(mags),a.expected_mags)
    columns=['MAG','assembly_gene','assembly_contig_length','sequence_length','sequence_sha256','same_MAG_exact_protein_hits','same_length_contig_hits','match_status','MAG_gene','MAG_contig','Start','End','Strand','same_MAG_exact_candidates','same_length_contig_candidates']
    out=Path(a.out);out.parent.mkdir(parents=True,exist_ok=True);status=Counter()
    with out.open('w') as h:
        w=csv.DictWriter(h,fieldnames=columns,delimiter='\t',lineterminator='\n');w.writeheader()
        for (mag,g),(cl,pl,sha) in sorted(target.items()):
            hits=found[(mag,pl,sha)];eligible=[x for x in hits if x[2]==cl]
            s='unique_exact_protein_same_MAG_and_contig_length' if len(eligible)==1 else ('ambiguous' if eligible else ('contig_length_mismatch' if hits else 'no_exact_protein_in_expected_MAG'))
            status[s]+=1
            r=dict(MAG=mag,assembly_gene=g,assembly_contig_length=cl,sequence_length=pl,sequence_sha256=sha,same_MAG_exact_protein_hits=len(hits),same_length_contig_hits=len(eligible),match_status=s,same_MAG_exact_candidates=';'.join(x[0] for x in hits),same_length_contig_candidates=';'.join(x[0] for x in eligible))
            if len(eligible)==1:r.update(zip(['MAG_gene','MAG_contig','Start','End','Strand'],[eligible[0][0],eligible[0][1],*eligible[0][3:]]))
            w.writerow(r)
    print('Verified CDS:',len(seen),'MAGs:',len(mags),'contigs:',len(contigs),'target loci:',len(target))
    for s,n in sorted(status.items()):print(s,n,sep='\t')
if __name__=='__main__':main()
