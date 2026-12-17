#!/usr/bin/env python3
"""Stream Bowtie2 --reorder SAM; count concordant pairs, retain legacy record-level filter."""
import sys,csv,gzip,argparse,itertools
from collections import Counter
p=argparse.ArgumentParser();p.add_argument('--categories',required=True);p.add_argument('--out',required=True);p.add_argument('--sample',required=True);p.add_argument('--reference',required=True);a=p.parse_args()
with gzip.open(a.categories,'rt') as f:lookup={r['contig']:(r['category'],r['MAG']) for r in csv.DictReader(f,delimiter='\t')}
counts=Counter();by_mag=Counter()
def records():
    for line in sys.stdin:
        if line.startswith('@'):sys.stdout.write(line);continue
        fields=line.rstrip('\n').split('\t');flag=int(fields[1])
        if flag & 0x900:counts['secondary_or_supplementary_records']+=1;continue
        yield fields[0],fields,flag,line
for name,group in itertools.groupby(records(),key=lambda x:x[0]):
    rr=list(group)
    if len(rr)!=2 or sorted(x[2]&0xc0 for x in rr)!=[64,128]:raise ValueError(f'Expected two primary mates for {name}, got {len(rr)}; check input names and SAM ordering')
    counts['input_pairs']+=1
    # exact previous per-record proper mapped q20 rule; preserve single surviving mate when the other fails q20.
    for _,f,flag,line in rr:
        if flag&2 and not flag&12 and int(f[4])>=20:
            assert f[2] in lookup
            counts['legacy_passing_records']+=1;counts['legacy_records:'+lookup[f[2]][0]]+=1;sys.stdout.write(line)
    if any(x[2]&4 for x in rr):counts['one_or_both_unmapped']+=1;continue
    if any(not x[2]&2 or x[2]&8 for x in rr) or rr[0][1][2]!=rr[1][1][2]:counts['not_concordant']+=1;continue
    contig=rr[0][1][2];category,mag=lookup[contig];counts['concordant_pairs_q0']+=1;counts['q0:'+category]+=1
    if min(int(x[1][4]) for x in rr)<20:counts['concordant_below_q20']+=1;continue
    counts['concordant_pairs_q20']+=1;counts['q20:'+category]+=1
    if mag:by_mag[mag]+=1
assert counts['input_pairs']>0
assert counts['input_pairs']==counts['one_or_both_unmapped']+counts['not_concordant']+counts['concordant_below_q20']+counts['concordant_pairs_q20']
assert counts['concordant_pairs_q20']==sum(v for k,v in counts.items() if k.startswith('q20:'))
with open(a.out+'.pairs.tsv','w') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['sample','reference','metric','count']);w.writerows((a.sample,a.reference,k,v) for k,v in sorted(counts.items()))
with open(a.out+'.MAG_pairs.tsv','w') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['sample','reference','MAG','q20_pairs']);w.writerows((a.sample,a.reference,k,v) for k,v in sorted(by_mag.items()))
