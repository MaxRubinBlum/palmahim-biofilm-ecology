#!/usr/bin/env python3
"""Orthogonal Pfam FCSD domain check; retain raw hits, no automatic assignments."""
import argparse,gzip,hashlib,pathlib,re,subprocess,urllib.request
p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--hmm',type=pathlib.Path,help='Optional local PF09242 HMM');p.add_argument('--threads',type=int,default=4);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
root=pathlib.Path(__file__).resolve().parent.parent
url='https://www.ebi.ac.uk/interpro/api/entry/pfam/PF09242/?annotation=hmm'
if a.hmm:
 data=a.hmm.read_bytes();source=str(a.hmm)
else:
 source=url
 with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'MRBlab-sulfur-validation/1.0'}),timeout=90) as r:data=r.read()
if data.startswith(b'\x1f\x8b'):data=gzip.decompress(data)
if not data.startswith(b'HMMER3') or not re.search(rb'^ACC\s+PF09242(?:\.\d+)?\s*$',data,re.M) or len(re.findall(rb'^NAME\s+',data,re.M))!=1:raise ValueError('Downloaded or supplied file is not a single PF09242 profile')
if not re.search(rb'^GA\s+',data,re.M):raise ValueError('Profile does not have curated GA thresholds')
hmm=a.out/'PF09242.hmm';hmm.write_bytes(data)
query=root/'results/sulfide_flavoprotein_queries.faa'
(a.out/'provenance.txt').write_text(f'Source: {source}\nHMM SHA256: {hashlib.sha256(data).hexdigest()}\nQuery SHA256: {hashlib.sha256(query.read_bytes()).hexdigest()}\n')
cmd=['hmmsearch','--cut_ga','--noali','--cpu',str(a.threads),'--domtblout',str(a.out/'PF09242.domtblout'),str(hmm),str(query)]
(a.out/'command.txt').write_text(' '.join(cmd)+'\n')
with open(a.out/'PF09242.log','w') as f:subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
print('Completed PF09242 domain check. Keep all raw hits for downstream integration.')
