#!/usr/bin/env python3
"""Targeted matched-read diagnostic; does not change counts or figures."""
import argparse, csv, gzip, hashlib, itertools, re, shutil, subprocess, sys
from collections import defaultdict, Counter
from pathlib import Path
import heapq

SAMPLES=('PT9','PT10','PM39')
KEY_MAGS=('MAG124','MAG034','MAG054','MAG100')
GROUPS={
    'methane_PmoA': {'PmoA'},
    'methane_PmoBC': {'PmoB','PmoC'},
    'methanol_oxidation': {'XoxF5'},
    'sulfur_DsrAB': {'DsrAB'},
    'sulfur_other': {'Sox','SoeABC','SQR','FccAB'},
    'nitrate_NarG': {'NarG'},
    'nitrate_Nap': {'Nap'},
    'carbon_fixation': {'RuBisCO_I','RuBisCO_II','PRK'},
    'denitrification': {'Nir','Nor','Nos'},
    'surface_interaction': {'T4aP','T2SS'},
}
RC=str.maketrans('ACGTRYMKSWBDHVNacgtrymkswbdhvn','TGCAYRKMSWVHDBNtgcayrkmswvhdbn')
CIGAR=re.compile(r'(\d+)([MIDNSHP=X])')

def op(path,mode='rt'):
    return gzip.open(path,mode) if str(path).endswith('.gz') else open(path,mode)
def rows(path):
    with op(path) as f:
        yield from csv.DictReader(f,delimiter='\t')
def write(path, records, fields):
    with open(path,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',extrasaction='ignore')
        w.writeheader(); w.writerows(records)
def scan(cmd):
    p=subprocess.Popen([str(x) for x in cmd],stdout=subprocess.PIPE,text=True)
    try:
        yield from p.stdout
    finally:
        p.stdout.close()
        r=p.wait()
        if r: raise RuntimeError(f'Command exited {r}: {cmd}')
def run(cmd,log,stdout=None):
    with open(log,'w') as e:
        if stdout is None:
            subprocess.run([str(x) for x in cmd],check=True,stdout=e,stderr=subprocess.STDOUT)
        else:
            with open(stdout,'w') as f:
                subprocess.run([str(x) for x in cmd],check=True,stdout=f,stderr=e)
def tag(f,key):
    for x in f[11:]:
        if x.startswith(key+':i:'): return int(x[5:])
    raise ValueError(f'Missing {key} for {f[0]}')
def flag(f): return int(f[1])
def mag(c): return c.split('_')[0] if re.match(r'^MAG\d+_',c) else ''
def is_asm(c): return c.startswith('ASM__')
def mapped_pair(f):
    return bool(flag(f)&2) and not flag(f)&12 and f[2]!='*' and f[6] in ('=',f[2])
def pair_score(f): return tag(f,'AS')+tag(f,'YS')
def ref_end(f):
    return int(f[3])+sum(int(n) for n,c in CIGAR.findall(f[5]) if c in 'MDN=X')-1
def signature(f):
    return (f[2],int(f[3]),bool(flag(f)&16),f[5],tag(f,'AS'))
def qname_hash(q): return int.from_bytes(hashlib.sha256(q.encode()).digest()[:8],'big')
def original_seq(f):
    seq,qual=f[9:11]
    if seq=='*' or qual=='*' or len(seq)!=len(qual) or 'H' in f[5]:
        raise ValueError('Cannot recover full read from baseline BAM')
    if flag(f)&16: seq=seq.translate(RC)[::-1]; qual=qual[::-1]
    return seq,qual

def select_genes(stage):
    a=stage/'results/audit'
    genes={r['gene']:r for r in rows(a/'target_CDS_comparison.tsv.gz')}
    mags=list(rows(a/'MAG_comparison.tsv'))
    bymarker=defaultdict(set)
    labels=defaultdict(set)
    for m in rows(stage/'membership.tsv.gz'):
        if m['gene'] not in genes: raise ValueError('Unknown membership gene')
        labels[m['gene']].add(m['marker'])
        if m['figure'] in ('Main6','Main7','Interaction'):
            for group, markers in GROUPS.items():
                if m['marker'] in markers:
                    bymarker[(m['figure'],group)].add(m['gene'])
    result={}
    for sample in SAMPLES:
        b='baseline_'+sample+'_count'; c='competitive_'+sample+'_count'
        reason=defaultdict(set)
        def top(ids,n,distinct=False):
            seen=set();out=[]
            for g in sorted(set(ids),key=lambda g:(-int(genes[g][b]),g)):
                if int(genes[g][b])<5: break
                G=genes[g]['MAG']
                if distinct and G in seen: continue
                out.append(g);seen.add(G)
                if len(out)>=n:break
            return out
        topm=[x['MAG'] for x in sorted(mags,key=lambda r:-float(r['frozen_'+sample+'_MAG_TPM']))[:3]]
        for M in sorted(set(KEY_MAGS)|set(topm)):
            for g in top((g for g,r in genes.items() if r['MAG']==M),2):
                reason[g].add('dominant_MAG')
        main='Main7' if sample=='PM39' else 'Main6'
        for group in GROUPS:
            pool=bymarker[(main,group)]|bymarker[('Interaction',group)]
            for g in top(pool,2,True):reason[g].add(group)
        retained=(g for g,r in genes.items() if int(r[b])>=20 and int(r[c])>=0.5*int(r[b]))
        for g in top(retained,3,True):reason[g].add('retained_control')
        result[sample]=[dict(sample=sample,gene=g,Chr=genes[g]['Chr'],Start=int(genes[g]['Start']),
            End=int(genes[g]['End']),Strand=genes[g]['Strand'],MAG=genes[g]['MAG'],
            baseline_count=int(genes[g][b]),competitive_count=int(genes[g][c]),
            marker=';'.join(sorted(labels[g])),selection=';'.join(sorted(reasons)))
            for g,reasons in sorted(reason.items())]
        if not result[sample]:raise ValueError(f'No selected genes: {sample}')
    return result

def candidate_gene_reads(lines,selected,n):
    bychr=defaultdict(list)
    for r in selected:bychr[r['Chr']].append(r)
    heaps=defaultdict(list)
    n_eligible=Counter()
    for line in lines:
        f=line.rstrip('\n').split('\t')
        if len(f)<11:raise ValueError('Invalid SAM')
        if not mapped_pair(f) or not flag(f)&64 or flag(f)&0x900 or int(f[4])<20:continue
        st,en=int(f[3]),ref_end(f)
        # For -s2, read 1 is antisense to the transcript. Require its entire alignment in the CDS.
        gene_strand='+' if flag(f)&16 else '-'
        q=f[0]; h=qname_hash(q)
        for r in bychr[f[2]]:
            if r['Start']<=st<=en<=r['End'] and r['Strand']==gene_strand:
                g=r['gene'];n_eligible[g]+=1; heap=heaps[g]
                x=(-h,q)
                if len(heap)<n:heapq.heappush(heap,x)
                elif x>heap[0]:heapq.heapreplace(heap,x)
    return {g:{x[1] for x in heap} for g,heap in heaps.items()},n_eligible

def extract_pairs(stage,sample,selected,work,n):
    bam=stage/'results/baseline'/f'{sample}.bam'
    bed=work/f'{sample}.bed'
    with bed.open('w') as f:
        for r in selected:f.write(f"{r['Chr']}\t{r['Start']-1}\t{r['End']}\n")
    selected_names,eligible=candidate_gene_reads(scan(['samtools','view','-L',bed,'-f','66','-F','2316','-q','20',bam]),selected,n)
    want=set().union(*selected_names.values()) if selected_names else set()
    if not want:raise ValueError(f'No eligible read1s for {sample}')
    names=work/f'{sample}.names.txt';names.write_text(''.join(q+'\n' for q in sorted(want)))
    pairs=defaultdict(dict); bad=set()
    for line in scan(['samtools','view','-N',names,'-F','2304',bam]):
        f=line.rstrip('\n').split('\t');q=f[0]
        if q not in want:raise ValueError('Unexpected read name')
        mate=flag(f)&192
        if mate not in (64,128) or mate in pairs[q]:bad.add(q);continue
        pairs[q][mate]=f
    valid={}
    for q,p in pairs.items():
        if q in bad or set(p)!={64,128}:continue
        r1,r2=p[64],p[128]
        if not all(mapped_pair(f) and int(f[4])>=20 for f in (r1,r2)) or r1[2]!=r2[2]:continue
        # Assert pair bookkeeping and score symmetry before replay.
        if int(r1[7])!=int(r2[3]) or int(r2[7])!=int(r1[3]):continue
        if pair_score(r1)!=tag(r1,'AS')+tag(r2,'AS') or pair_score(r2)!=pair_score(r1):raise ValueError('Inconsistent AS/YS')
        valid[q]=(r1,r2)
    if len(valid)<0.9*len(want):raise ValueError(f'{sample}: only {len(valid)}/{len(want)} selected pairs recoverable')
    with open(work/f'{sample}.R1.fq','w') as a,open(work/f'{sample}.R2.fq','w') as b:
        for q,(r1,r2) in sorted(valid.items()):
            for f,r in ((a,r1),(b,r2)):
                seq,qual=original_seq(r);f.write(f'@{q}\n{seq}\n+\n{qual}\n')
    return selected_names,eligible,valid

def parse_default(path,expected):
    groups=defaultdict(dict)
    with open(path) as f:
        for line in f:
            if line.startswith('@'):continue
            r=line.rstrip('\n').split('\t');q=r[0];mate=flag(r)&192
            if q not in expected or mate not in (64,128) or mate in groups[q] or flag(r)&0x900:
                raise ValueError('Invalid primary alignment output')
            groups[q][mate]=r
    if set(groups)!=set(expected) or any(set(v)!={64,128} for v in groups.values()):raise ValueError('Missing primary mate')
    return {q:(v[64],v[128]) for q,v in groups.items()}

def concordant(p):
    return all(mapped_pair(r) for r in p) and p[0][2]==p[1][2]
def replay_ok(before,after):
    return concordant(after) and all(int(r[4])>=20 for r in after) and all(signature(a)==signature(b) for a,b in zip(before,after))
def alt_hits(path,expected):
    hits=defaultdict(list)
    with open(path) as f:
        for line in f:
            if line.startswith('@'):continue
            r=line.rstrip('\n').split('\t')
            if r[0] not in expected:raise ValueError('Unexpected read in -k output')
            if flag(r)&64 and mapped_pair(r) and not flag(r)&2048:
                hits[r[0]].append((r[2],int(r[3]),ref_end(r),pair_score(r)))
    return hits

def summarize(sample,selected,gene_qnames,eligible,original,base,comp,alternatives,k):
    accepted={q for q in original if replay_ok(original[q],base[q])}
    if len(accepted)<.95*len(original):
        raise ValueError(f'{sample}: baseline replay parity {len(accepted)}/{len(original)} below 95%; do not interpret')
    evidence={}; hitinfo=defaultdict(dict)
    for q in accepted:
        origin=original[q][0][2];bs=pair_score(original[q][0]);cp=comp[q]
        hits=list(alternatives[q]); cap=len(hits)>=k
        if concordant(cp):hits.append((cp[0][2],int(cp[0][3]),ref_end(cp[0]),pair_score(cp[0])))
        asm=[(c,st,en,sc) for c,st,en,sc in hits if is_asm(c) and sc>=bs]
        othermag=any(mag(c) and mag(c)!=mag(origin) and sc>=bs for c,st,en,sc in hits)
        cs=pair_score(cp[0]) if concordant(cp) else None
        cpclass=('original_contig' if cp[0][2]==origin else 'same_MAG' if mag(cp[0][2])==mag(origin) else
                 'other_MAG' if mag(cp[0][2]) else 'assembly') if concordant(cp) else 'nonconcordant'
        evidence[q]=dict(default_class=cpclass,default_q20=concordant(cp) and min(int(r[4]) for r in cp)>=20,
            default_score=cs,baseline_score=bs,asm_tie=bool(asm) and max(x[3] for x in asm)==bs,
            asm_better=bool(asm) and max(x[3] for x in asm)>bs,
            other_mag=othermag,cap=cap,asm=asm)
    out=[]; hitsout=[]
    for r in selected:
        g=r['gene']; qs=gene_qnames.get(g,set()); good=qs&accepted
        d=Counter()
        for q in good:
            e=evidence[q];d['default_'+e['default_class']]+=1
            if e['default_q20']:d['default_q20']+=1
            if e['default_q20'] and e['default_class'] in ('original_contig','same_MAG'):d['default_original_MAG_q20']+=1
            for key in ('asm_tie','asm_better','other_mag','cap'):
                if e[key]:d[key]+=1
            if not (e['asm_tie'] or e['asm_better']):d['no_equal_better_assembly_observed']+=1
            if e['default_score'] is not None:
                d['default_score_higher']+=e['default_score']>e['baseline_score']
                d['default_score_equal']+=e['default_score']==e['baseline_score']
                d['default_score_lower']+=e['default_score']<e['baseline_score']
            best={}
            for c,st,en,sc in e['asm']:
                old=best.get(c)
                if old is None or sc>old[2]:best[c]=(st,en,sc)
            for c,(st,en,sc) in best.items():
                k2=(sample,g,c)
                hitinfo[k2][q]=(st,en,sc-e['baseline_score'])
        out.append({**r,**d,'eligible_read1':eligible[g],'sampled_names':len(qs),'recovered_pairs':len(qs&set(original)),
            'baseline_replay_pairs':len(good)})
    # Only aggregated competitor records leave the workstation. Count a pair once/contig.
    for (s,g,c),v in hitinfo.items():
        hitsout.append(dict(sample=s,gene=g,competitor=c,support_pairs=len(v),
            better_pairs=sum(delta>0 for st,en,delta in v.values()),equal_pairs=sum(delta==0 for st,en,delta in v.values()),
            min_read1_start=min(st for st,en,delta in v.values()),max_read1_end=max(en for st,en,delta in v.values())))
    return out,hitsout,dict(sample=sample,selected_unique_pairs=len(set().union(*gene_qnames.values())),
        recovered_unique_pairs=len(original),exact_baseline_replay_pairs=len(accepted),
        tested_unique_pairs=len(evidence),same_MAG_default_Q20=sum(e['default_q20'] and e['default_class'] in ('same_MAG','original_contig') for e in evidence.values()),
        equal_assembly_observed=sum(e['asm_tie'] for e in evidence.values()),better_assembly_observed=sum(e['asm_better'] for e in evidence.values()),
        other_MAG_equal_better_observed=sum(e['other_mag'] for e in evidence.values()),k_cap_reached=sum(e['cap'] for e in evidence.values()))

def fasta(path):
    name=None; parts=[]
    with op(path) as f:
        for line in f:
            if line.startswith('>'):
                if name is not None:yield name,''.join(parts).upper()
                name=line[1:].split()[0];parts=[]
            else:parts.append(line.strip())
    if name is not None:yield name,''.join(parts).upper()

def annotate_competitors(stage, hits):
    wanted={r['competitor'] for r in hits}
    meta={}
    ref=dict((r['key'],r['path']) for r in rows(stage/'references.tsv'))
    orig={c[len('ASM__'):]:c for c in wanted}
    for r in rows(ref['assembly_metadata']):
        if r['Contig'] in orig:meta[orig[r['Contig']]]=r
    if set(meta)!=wanted:raise ValueError('Missing competitor metadata')
    for r in hits:
        m=meta[r['competitor']];r['status']=m.get('Status','');r['assembly_sample']=m.get('AssemblySample','')
    return hits

def sequence_check(stage, selected, hits, work, out, threads):
    # Compare top 5 observed equal/better assembly competitors per gene across all libraries.
    combined=Counter(); intervals=defaultdict(list)
    for r in hits:
        key=(r['gene'],r['competitor']);combined[key]+=r['support_pairs']
        intervals[key].append((r['min_read1_start'],r['max_read1_end']))
    per_gene=defaultdict(list)
    for (g,c),n in combined.items():per_gene[g].append((c,n))
    chosen={(g,c) for g,v in per_gene.items() for c,n in sorted(v,key=lambda x:(-x[1],x[0]))[:5]}
    fields=['gene','competitor','support_pairs_across_libraries','best_hsp_identity_pct','best_hsp_query_coverage_pct','HSP_length','query_length','subject_start','subject_end','overlaps_read1_envelope','evalue','bitscore','classification']
    if not chosen or not shutil.which('blastn'):
        (out/'sequence_check_status.txt').write_text('No eligible competitor loci or blastn unavailable; read-level evidence is complete.\n')
        write(out/'CDS_overlap.tsv',[],fields);return
    geneinfo={r['gene']:r for r in selected};wanted_genes={g for g,c in chosen}; wanted_contigs={c for g,c in chosen}|{geneinfo[g]['Chr'] for g in wanted_genes}
    seqs={}
    for name,seq in fasta(stage/'reference/MAG_plus_assembly.fasta'):
        if name in wanted_contigs:seqs[name]=seq
        if len(seqs)==len(wanted_contigs):break
    if set(seqs)!=wanted_contigs:raise ValueError('Missing selected competing reference contigs')
    # Per-gene subject is limited to observed competitors; no all-assembly BLAST database.
    result=[]
    for g in sorted(wanted_genes):
        r=geneinfo[g];seq=seqs[r['Chr']][r['Start']-1:r['End']]
        if len(seq)!=r['End']-r['Start']+1:raise ValueError('CDS coordinates outside contig')
        if r['Strand']=='-':seq=seq.translate(RC)[::-1]
        qf=work/'query.fa';sf=work/'subjects.fa';bf=work/'blast.tsv'
        qf.write_text(f'>{g}\n{seq}\n')
        cs=sorted(c for gg,c in chosen if gg==g)
        with sf.open('w') as f:
            for c in cs:f.write(f'>{c}\n{seqs[c]}\n')
        run(['blastn','-task','megablast','-query',qf,'-subject',sf,'-dust','no','-soft_masking','false','-max_hsps','20','-outfmt','6 qseqid sseqid pident length qstart qend sstart send qlen evalue bitscore'],work/'blast.log',bf)
        best={}
        with bf.open() as f:
            for line in f:
                row=line.rstrip('\n').split('\t')
                if len(row)!=11 or row[0]!=g:raise ValueError('Unexpected BLAST output')
                c=row[1]; cov=100*(abs(int(row[5])-int(row[4]))+1)/int(row[8]); ident=float(row[2])
                # choose best bit-scoring single HSP, not sum of unrelated fragments.
                if c not in best or float(row[10])>float(best[c][0][10]):best[c]=(row,cov,ident)
        for c in cs:
            x=dict(gene=g,competitor=c,support_pairs_across_libraries=combined[g,c],classification='no_megablast_HSP')
            if c in best:
                row,cov,ident=best[c]
                l,h=sorted((int(row[6]),int(row[7])))
                overlaps=any(max(l,a)<=min(h,b) for a,b in intervals[g,c])
                x.update(best_hsp_identity_pct=ident,best_hsp_query_coverage_pct=round(cov,3),HSP_length=row[3],query_length=row[8],subject_start=row[6],subject_end=row[7],overlaps_read1_envelope=int(overlaps),evalue=row[9],bitscore=row[10],
                    classification='near_identical_CDS' if overlaps and cov>=95 and ident>=99 else 'close_full_CDS' if overlaps and cov>=90 and ident>=95 else 'HSP_outside_read1_envelope' if not overlaps else 'partial_or_more_divergent_HSP')
            result.append(x)
    write(out/'CDS_overlap.tsv',result,fields)
    (out/'sequence_check_status.txt').write_text(f'Megablast complete for {len(chosen)} observed gene/competitor combinations; single best HSP per pair.\n')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--stage10',default='RNA_competitive_stage10',type=Path)
    p.add_argument('--out',default='RNA_competitive_stage10b_results',type=Path)
    p.add_argument('--threads',type=int,default=16)
    p.add_argument('--pairs-per-gene',type=int,default=30)
    p.add_argument('--k',type=int,default=10)
    p.add_argument('--select-only',action='store_true',help='write selection only; no mapping')
    a=p.parse_args(); stage=a.stage10.resolve(); root=a.out.resolve()
    if root.exists():raise SystemExit(f'Refusing to overwrite {root}')
    if min(a.threads,a.pairs_per_gene,a.k)<1:raise SystemExit('Positive arguments required')
    parity=list(rows(stage/'results/audit/baseline_audit.tsv'))
    if {x['sample'] for x in parity}!=set(SAMPLES) or any(int(r['CDS_with_different_counts']) or int(r['absolute_count_difference']) for r in parity):
        raise SystemExit('Stage 10 count parity not established')
    selected=select_genes(stage); allselected=[x for v in selected.values() for x in v]; root.mkdir()
    out=root/'audit';out.mkdir();work=root/'work';work.mkdir()
    gene_fields=['sample','gene','Chr','Start','End','Strand','MAG','baseline_count','competitive_count','marker','selection']
    write(out/'selected_genes.tsv',allselected,gene_fields)
    if a.select_only:return
    for t in ('samtools','bowtie2'):
        if not shutil.which(t):raise SystemExit(f'Missing {t}')
    ver=subprocess.check_output(['bowtie2','--version'],text=True)
    if not re.search(r'version\s+2\.4\.5(?:\s|$)',ver):raise SystemExit('Require original Bowtie2 2.4.5 in PATH')
    (out/'bowtie2_version.txt').write_text(ver)
    (out/'samtools_version.txt').write_text(subprocess.check_output(['samtools','--version'],text=True))
    (out/'parameters.txt').write_text(f'pairs_per_gene={a.pairs_per_gene}\nk={a.k}\nthreads={a.threads}\nBowtie2 --very-sensitive --reorder; original Stage 10 indices\n')
    for arm in ('baseline','competitive'):
        if not any((stage/'reference'/f'{arm}.1.{ext}').is_file() for ext in ('bt2','bt2l')):
            raise SystemExit(f'Missing existing index: {arm}')
    allrows=[];allhits=[];sampleqc=[]
    for s in SAMPLES:
        print(f'{s}: selecting/reconstructing baseline read pairs',flush=True)
        gq,eligible,original=extract_pairs(stage,s,selected[s],work,a.pairs_per_gene)
        for arm,kval in (('baseline',None),('competitive',None),('competitive',a.k)):
            term=f'{s}.{arm}'+(f'.k{kval}' if kval else '')
            cmd=['bowtie2','--very-sensitive','--reorder','--no-hd','--no-sq','-p',a.threads,'-x',stage/'reference'/arm,
                 '-1',work/f'{s}.R1.fq','-2',work/f'{s}.R2.fq']
            if kval:cmd+=['-k',kval]
            print(f'{s}: {term} remapping ({len(original)} pairs)',flush=True)
            run(cmd,root/f'{term}.log',work/f'{term}.sam')
        b=parse_default(work/f'{s}.baseline.sam',original); c=parse_default(work/f'{s}.competitive.sam',original)
        hits=alt_hits(work/f'{s}.competitive.k{a.k}.sam',original)
        r,h,q=summarize(s,selected[s],gq,eligible,original,b,c,hits,a.k)
        allrows+=r;allhits+=h;sampleqc.append(q)
        print(q,flush=True)
    counters=['eligible_read1','sampled_names','recovered_pairs','baseline_replay_pairs','default_original_contig','default_same_MAG','default_other_MAG','default_assembly','default_nonconcordant','default_q20','default_original_MAG_q20','asm_tie','asm_better','no_equal_better_assembly_observed','other_mag','cap','default_score_higher','default_score_equal','default_score_lower']
    for r in allrows:
        for f in counters:r.setdefault(f,0)
    write(out/'gene_read_audit.tsv',allrows,gene_fields+counters)
    write(out/'sample_replay_qc.tsv',sampleqc,list(sampleqc[0]))
    annotate_competitors(stage,allhits)
    hf=['sample','gene','competitor','status','assembly_sample','support_pairs','better_pairs','equal_pairs','min_read1_start','max_read1_end']
    write(out/'observed_assembly_competitors.tsv',allhits,hf)
    print('Checking selected CDS against observed competing contigs',flush=True)
    sequence_check(stage,allselected,allhits,work,out,a.threads)
    print('Completed. Archive audit/ and *.log only, not work/ FASTQs or SAMs.',flush=True)

if __name__=='__main__':main()
