#!/usr/bin/env python3
"""Screen missing diagnostic KOfam markers only in selected alternative-carbon-fixation candidate MAGs.
Requires Python, pandas, hmmsearch and original local METABOLIC KOfam database.
"""
import argparse,csv,gzip,hashlib,pathlib,re,subprocess,tarfile,collections,shutil
import pandas as pd
P=pathlib.Path

def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()
def fasta(path):
    op=gzip.open if str(path).endswith('.gz') else open
    with op(path,'rt') as f:
        title=None;parts=[]
        for l in f:
            if l.startswith('>'):
                if title is not None:yield title,''.join(parts)
                title=l[1:].strip();parts=[]
            else:parts.append(l.strip())
        if title is not None:yield title,''.join(parts)
def union(intervals):
    n=0;end=0
    for a,b in sorted(intervals):
        n+=max(0,b-max(a-1,end));end=max(end,b)
    return n

def main():
    p=argparse.ArgumentParser();p.add_argument('--base',type=P,required=True);p.add_argument('--catalogue',type=P,required=True);p.add_argument('--out',type=P,required=True);p.add_argument('--ko-dir',type=P,default=P('/home/bioinf/bin/metabolic/METABOLIC/kofam_database'));p.add_argument('--threads',type=int,default=12);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True);root=P(__file__).resolve().parent.parent;ids=(root/'results/focal_additional_KOs.txt').read_text().split();assert len(ids)==len(set(ids));focal=set(pd.read_csv(root/'results/Alternative_carbon_focal_MAGs.tsv',sep='\t').MAG);assert focal
    rev=a.base/'revision';matchfile=rev/'contig_mapping/exact_MAG_assembly_matches.tsv.gz';gdir=rev/'rps3/genes'
    matches=pd.read_csv(matchfile,sep='\t',dtype=str);m=matches.groupby('Assembly_contig').MAG.agg(lambda x: sorted(set(x)));exact={c:v[0] for c,v in m.items() if len(v)==1};assert len(set(exact.values()))==565;exact={c:m for c,m in exact.items() if m in focal};assert set(exact.values())==focal
    with tarfile.open(a.catalogue) as z:
        old=pd.read_csv(z.extractfile('catalogue/all_candidate_genes.tsv.gz'),sep='\t',compression='gzip',low_memory=False)
        samples=pd.read_csv(z.extractfile('summary/screening_status.tsv'),sep='\t').Sample.tolist()
    old=old[(old.Representation=='Exact_MAG_contig')&(old.Exact_MAG_count==1)&(~old.Assignment_conflict)&old.Exact_MAGs.isin(focal)]
    assert old.Gene.is_unique
    disagree=old[old.Contig.map(exact)!=old.Exact_MAGs]
    if len(disagree):raise ValueError(f'Exact contig map disagrees with {len(disagree)} old candidate rows; inspect mapping before screening')
    old_lengths=old.set_index('Gene').Sequence_length.to_dict();seen_old=set();seen=set();meta=[];manifest=[];counts=[];query=a.out/'representative_assembly_proteins.faa'
    with open(query,'w') as o:
        for sample in samples:
            path=gdir/f'{sample}.faa';assert path.is_file(),path
            n=0
            for title,seq in fasta(path):
                gene=title.split()[0];contig=gene.rsplit('_',1)[0]
                if contig not in exact:continue
                if gene in seen:raise ValueError(f'Duplicate ORF {gene}')
                seen.add(gene);n+=1;seq=seq.rstrip('*')
                partial=re.search(r'(?:^|[;\s])partial=([01]{2})(?:;|\s|$)',title)
                if not partial:raise ValueError(f'No Prodigal partial flag for {gene}: {title}')
                if gene in old_lengths:
                    assert len(seq)==old_lengths[gene],(gene,len(seq),old_lengths[gene]);seen_old.add(gene)
                meta.append((gene,contig,sample,exact[contig],partial.group(1),len(seq)));o.write(f'>{gene}\n{seq}\n')
            counts.append((sample,n));manifest.append((str(path),sha(path)))
    assert seen_old==set(old_lengths),f'Missing {len(set(old_lengths)-seen_old)} previously catalogued exact MAG ORFs'
    metadata=pd.DataFrame(meta,columns=['Gene','Contig','Sample','Exact_MAGs','Prodigal_partial','Sequence_length']);assert set(metadata.Exact_MAGs)==focal;metadata['Complete_ORF']=metadata.Prodigal_partial=='00'
    pd.DataFrame(counts,columns=['Sample','Exact_MAG_proteins']).to_csv(a.out/'screen_input_counts.tsv',sep='\t',index=False)
    pd.DataFrame(manifest+[(str(matchfile),sha(matchfile)),(str(a.catalogue),sha(a.catalogue)),(str(a.ko_dir/'ko_list'),sha(a.ko_dir/'ko_list'))],columns=['Source','SHA256']).to_csv(a.out/'source_SHA256.tsv',sep='\t',index=False)
    with open(a.ko_dir/'ko_list') as f:ko={r['knum']:r for r in csv.DictReader(f,delimiter='\t')}
    selected=[];skipped=[];hmm=a.out/'carbon_markers.hmm'
    with open(hmm,'wb') as f:
        for k in ids:
            path=a.ko_dir/'profiles'/f'{k}.hmm';r=ko.get(k,{})
            try:
                threshold=float(r.get('threshold','-'));score=r.get('score_type');assert score in ('full','domain');raw=path.read_bytes()
            except (ValueError,AssertionError,OSError):skipped.append((k,'Missing HMM or curated threshold'));continue
            names=re.findall(rb'^NAME\s+(\S+)',raw,flags=re.M);assert len(names)==1;name=names[0].decode()
            selected.append(dict(Model=k,HMM_name=name,Threshold=threshold,Score_type=score,Annotation=r.get('definition',''),SHA256=sha(path)));f.write(raw.rstrip()+b'\n')
    s=pd.DataFrame(selected);assert not s.empty and s.HMM_name.is_unique;s.to_csv(a.out/'selected_models.tsv',sep='\t',index=False);pd.DataFrame(skipped,columns=['Model','Reason']).to_csv(a.out/'skipped_models.tsv',sep='\t',index=False)
    dom=a.out/'additional.domtblout';cmd=['hmmsearch','--cpu',str(a.threads),'--noali','--domtblout',str(dom),str(hmm),str(query)]
    (a.out/'command.txt').write_text(' '.join(cmd)+'\n');(a.out/'software.txt').write_text(subprocess.check_output(['hmmsearch','-h'],text=True).splitlines()[1]+'\n')
    with open(a.out/'hmmsearch.log','w') as f:subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
    sm=s.set_index('HMM_name').to_dict('index');by=collections.defaultdict(list)
    with open(dom) as f:
        for l in f:
            if l.startswith('#'):continue
            z=l.split(maxsplit=22);r=sm[z[3]];by[(z[0],z[3])].append(z)
    hits=[]
    for (gene,name),ds in by.items():
        r=sm[name];best=max(ds,key=lambda z:float(z[13]));full=float(best[7]);domain=float(best[13]);score=full if r['Score_type']=='full' else domain
        if score<r['Threshold']:continue
        sig=[z for z in ds if float(z[12])<=.01];hc=union([(int(z[15]),int(z[16])) for z in sig])/int(best[5]);tc=union([(int(z[17]),int(z[18])) for z in sig])/int(best[2]);hits.append(dict(Gene=gene,Model=r['Model'],Annotation=r['Annotation'],Threshold=r['Threshold'],Score_type=r['Score_type'],Protein_length=int(best[2]),HMM_length=int(best[5]),Full_score=full,Domain_score=domain,Full_evalue=float(best[6]),Domain_iEvalue=float(best[12]),Union_HMM_coverage_iE01=hc,Union_target_coverage_iE01=tc,Alignment_from=int(best[17]),Alignment_to=int(best[18])))
    fields=['Gene','Model','Annotation','Threshold','Score_type','Protein_length','HMM_length','Full_score','Domain_score','Full_evalue','Domain_iEvalue','Union_HMM_coverage_iE01','Union_target_coverage_iE01','Alignment_from','Alignment_to'];df=pd.DataFrame(hits,columns=fields).merge(metadata,on='Gene',validate='many_to_one');df['Representation']='Exact_MAG_contig';df['Exact_MAG_count']=1;df['Assignment_conflict']=False
    df.to_csv(a.out/'additional_candidate_hits.tsv.gz',sep='\t',index=False,compression='gzip');wanted=set(df.Gene)
    with open(a.out/'additional_candidate_proteins.faa','w') as o:
        for name,seq in fasta(query):
            if name in wanted:o.write(f'>{name}\n{seq}\n')
    with open(dom,'rb') as f,gzip.open(str(dom)+'.gz','wb') as o:shutil.copyfileobj(f,o)
    dom.unlink();query.unlink();print(f'{len(ids)} requested; {len(selected)} screened; {len(skipped)} skipped; {len(metadata)} proteins from {metadata.Exact_MAGs.nunique()} MAGs; {len(df)} threshold-passing model/gene hits')
if __name__=='__main__':main()
