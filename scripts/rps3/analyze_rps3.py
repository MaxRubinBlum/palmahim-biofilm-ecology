#!/usr/bin/env python3
"""Run with extracted rps3/ and SingleM export directories and an output directory."""
import argparse
from pathlib import Path
from itertools import combinations
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import mannwhitneyu, spearmanr, kruskal
from scipy.spatial.distance import pdist, squareform

def read(p): return pd.read_csv(p,sep='\t')
def entropy(a):
    a=np.asarray(a,float); t=a.sum(axis=-1,keepdims=True)
    p=np.divide(a,t,out=np.zeros_like(a),where=t>0)
    return -(p*np.log(np.maximum(p,1e-300))).sum(axis=-1)
def save(x,p,index=False): x.to_csv(p,sep='\t',index=index)
def run(r,sm,out):
    out.mkdir(parents=True,exist_ok=True)
    rng=np.random.default_rng(42)
    d=r/'diversity'; marker=read(d/'rpS3_exact_MAG_marker_audit.tsv'); assert len(marker)==2144 and marker.Gene.is_unique
    meta=read(sm/'beta_diversity/sample_metadata.tsv').set_index('Sample')
    order=['Bio1','Bio2','Bio3','Bio4','Bio6','Bio7','Bio8','Bio9','PM27','PM28','PM29','PM30','PM39','EGGPM35','EGGPM36','PBB','PBT','CrabPM21','AnemPM22']; meta=meta.loc[order]
    save(meta,out/'sample_metadata.tsv',True)
    tables={s:pd.concat([read(r/f'mapping/counts_eq/{s}_R{mate}.eq.tsv') for mate in [1,2]],ignore_index=True).groupby(['Identity','Read_length','Genes'],as_index=False).Reads.sum() for s in order}
    audit=[]; results=[]; rare=[]; matrices={}; qc=[]; cross=[]
    for aa,filename in [(97,'rpS3_0.97_cluster.tsv'),(99,'rpS3_99_cluster.tsv'),(100,'rpS3_1.00_cluster.tsv')]:
        cl=pd.read_csv(r/'clusters'/filename,sep='\t',header=None,names=['OTU','Gene']); assert cl.Gene.is_unique and set(cl.Gene)==set(marker.Gene)
        merged=cl.merge(marker.drop(columns='OTU'),on='Gene',validate='one_to_one')
        om=read(d/f'OTU_metadata_AA{aa}.tsv').set_index('OTU'); assert set(om.index)==set(cl.OTU)
        assert merged.groupby('OTU').Domain.nunique().max()==1
        a=merged.groupby('OTU').agg(Direct=('Exact_MAG_contig','any'),Linked=('Bin_linked','any'),Domain=('Domain','first'))
        a=a.loc[om.index]; assert (a.Linked==om.MAG_linked).all(); assert (a.Direct<=a.Linked).all()
        if aa==99: save(a.join(om[['Median_target_length']]),out/'OTU_representation_AA99.tsv',True)
        for domain,ix in [('Bacteria',a.Domain.eq('Bacteria')),('Archaea',a.Domain.eq('Archaea')),('Prokaryotes',a.Domain.notna())]:
            audit.append(dict(AA=aa,Domain=domain,OTUs=int(ix.sum()),Direct=int((ix&a.Direct).sum()),Linked=int((ix&a.Linked).sum())))
        gid=cl.set_index('Gene').OTU.map({x:i for i,x in enumerate(om.index)}).to_dict()
        lens=om.Median_target_length.to_numpy(); bac=a.Domain.eq('Bacteria').to_numpy(); direct=a.Direct.to_numpy(); linked=a.Linked.to_numpy()
        for nt in [97,99]:
            mat=[]
            old=pd.read_csv(d/f'fractional_abundance_AA{aa}_NT{nt}.tsv',sep='\t',index_col=0).loc[order,om.index]
            for s,t in tables.items():
                t=t.loc[np.isclose(t.Identity,nt/100)]
                rs=[]; cs=[]; vs=[]; counts=[]; keep=[]; n_cross=0; n_arch=0
                for i,row in enumerate(t.itertuples(index=False)):
                    ids=sorted({gid[g] for g in row.Genes.split(';')}); assert ids
                    k=int(row.Reads); counts.append(k)
                    b=bac[ids]; keep.append(bool(b.all())); n_cross+=k*int(b.any() and not b.all()); n_arch+=k*int(not b.any())
                    rs.extend([i]*len(ids)); cs.extend(ids); vs.extend(1/len(ids)/np.maximum(lens[ids]-row.Read_length+1,1))
                w=sparse.csr_matrix((vs,(rs,cs)),shape=(len(counts),len(om))); counts=np.array(counts,dtype=np.int64); keep=np.array(keep)
                full=np.asarray(counts@w).ravel(); assert np.allclose(full,old.loc[s],rtol=1e-10,atol=1e-12),(aa,nt,s)
                w=w[keep]; c=counts[keep]; v=np.asarray(c@w).ravel(); assert np.all(v[~bac]==0)
                mat.append(v)
                results.append(dict(Sample=s,AA=aa,NT=nt,Domain='Bacteria',Eligible_reads=int(c.sum()),Cross_domain_reads=n_cross,Archaea_only_reads=n_arch,Direct_pct=100*v[direct].sum()/v.sum(),Linked_pct=100*v[linked].sum()/v.sum(),Shannon=float(entropy(v)),Observed_OTUs=int((v>0).sum())))
                results.append(dict(Sample=s,AA=aa,NT=nt,Domain='Prokaryotes',Eligible_reads=int(counts.sum()),Cross_domain_reads=n_cross,Archaea_only_reads=n_arch,Direct_pct=100*full[direct].sum()/full.sum(),Linked_pct=100*full[linked].sum()/full.sum(),Shannon=float(entropy(full)),Observed_OTUs=int((full>0).sum())))
                if aa==99 and nt==97:
                    assert c.sum()>=10000
                    # Rarefy integer equivalence-class counts, then apply the original fractional and effective-length weighting.
                    for depth in [100,250,500,1000,2500,5000,7500,10000]:
                        draws=rng.multivariate_hypergeometric(c,depth,size=100)
                        weights=np.asarray(draws@w)
                        h=entropy(weights)
                        rare.append(dict(Sample=s,Depth=depth,Replicates=100,Shannon_mean=h.mean(),Shannon_sd=h.std(),Richness_mean=(weights>0).sum(axis=1).mean()))
            if aa==99 and nt==97: matrices['primary']=pd.DataFrame(mat,index=order,columns=om.index)
    audit=pd.DataFrame(audit); res=pd.DataFrame(results); rare=pd.DataFrame(rare); rare['Substrate']=rare.Sample.map(meta.Substrate)
    save(audit,out/'cluster_recovery.tsv'); save(res,out/'recovery_sensitivity.tsv'); save(rare,out/'rarefaction.tsv')
    primary=res.query("AA==99 and NT==97 and Domain=='Bacteria'").set_index('Sample').join(meta)
    smrec=read(sm/'analysis_filtered/sample_recovery_imperfect.tsv').query("domain=='d__Bacteria'").set_index('sample')
    primary['SingleM_pct']=smrec.MAG_linked
    primary['Rarefied_Shannon']=rare.query('Depth==10000').set_index('Sample').Shannon_mean
    primary['SingleM_Shannon']=read(sm/'rarefaction/sample_rarefaction.tsv').query('Depth==1000 and Minimum_hits==1').set_index('Sample').Median_Shannon
    save(primary,out/'primary_bacterial_results.tsv',True)
    print(audit.to_string(index=False)); print(primary[['Eligible_reads','Cross_domain_reads','Direct_pct','Linked_pct','SingleM_pct','Rarefied_Shannon']].round(3).to_string())
    stat=[]
    for depth,g in rare.groupby('Depth'):
        vals=[g.loc[g.Substrate==s,'Shannon_mean'] for s in ['Carbonate','Plastic','Shark_egg','ARMS']]
        test=mannwhitneyu(*vals[:2],alternative='two-sided',method='exact'); kw=kruskal(*vals)
        stat.append(dict(Depth=depth,Carbonate_median=vals[0].median(),Plastic_median=vals[1].median(),U=test.statistic,P=test.pvalue,KW_H=kw.statistic,KW_P=kw.pvalue))
    save(pd.DataFrame(stat),out/'alpha_tests.tsv'); print(pd.DataFrame(stat).to_string(index=False))
    for field in ['Direct_pct','Linked_pct','Rarefied_Shannon']:
        rho,p=spearmanr(primary[field],primary['SingleM_Shannon' if field=='Rarefied_Shannon' else 'SingleM_pct']); print(field,'Spearman',rho,p)
    v=matrices['primary']; v=v.div(v.sum(axis=1),axis=0); save(v,out/'bacterial_relative_abundance_AA99_NT97.tsv',True)
    D=squareform(pdist(v,metric='braycurtis')); save(pd.DataFrame(D,index=order,columns=order),out/'bray_curtis.tsv',True)
    # PCoA on square-root Bray-Curtis; positive eigenvalues are used for axis percentages.
    J=np.eye(len(order))-np.ones((len(order),len(order)))/len(order); G=-.5*J@D@J
    e,z=np.linalg.eigh(G); e=e[::-1]; z=z[:,::-1]; assert e.min()>-1e-9
    pct=100*e[:2]/e[e>0].sum(); pc=pd.DataFrame(z[:,:2]*np.sqrt(e[:2]),index=order,columns=['PC1','PC2']).join(meta)
    save(pc,out/'PCoA.tsv',True); save(pd.DataFrame({'Axis':[1,2],'Variance_pct':pct}),out/'PCoA_variance.tsv')
    # PERMANOVA on sqrt distances; sample-level labels, not OTUs.
    def test(groups,exact=False):
        ids=np.flatnonzero(meta.Substrate.isin(groups)); labels=meta.Substrate.iloc[ids].to_numpy(); ds=D[np.ix_(ids,ids)]; n=len(ids); k=len(groups); total=ds.sum()/(2*n)
        def f(lab):
            within=sum(ds[np.ix_(lab==g,lab==g)].sum()/(2*(lab==g).sum()) for g in groups)
            return ((total-within)/(k-1))/(within/(n-k)),(total-within)/total
        obs,r2=f(labels)
        if exact:
            perm=[]
            for c in combinations(range(n),int((labels==groups[0]).sum())):
                lab=np.full(n,groups[1],dtype=object); lab[list(c)]=groups[0]; perm.append(f(lab)[0])
            p=np.mean(np.array(perm)>=obs-1e-12); nperm=len(perm)
        else:
            nperm=9999; p=(1+sum(f(rng.permutation(labels))[0]>=obs-1e-12 for _ in range(nperm)))/(nperm+1)
        return dict(Comparison=' vs '.join(groups),N=n,F=obs,R2=r2,P=p,Permutations=nperm,Exact=exact)
    beta=pd.DataFrame([test(['Carbonate','Plastic','Shark_egg','ARMS']),test(['Carbonate','Plastic'],True)]); save(beta,out/'beta_tests.tsv'); print(beta.to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('rps3',type=Path); p.add_argument('singlem',type=Path); p.add_argument('output',type=Path); a=p.parse_args(); run(a.rps3,a.singlem,a.output)
