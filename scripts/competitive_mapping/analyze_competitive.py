#!/usr/bin/env python3
"""Consolidated analysis of competitive recruitment, using the exported archive and manuscript tables.
Run with --archive, --s3, --s4, --rps3 and --out. No workstation paths required.
"""
import argparse, tarfile
from pathlib import Path
import numpy as np
import pandas as pd
from itertools import combinations

p=argparse.ArgumentParser()
for k in ("archive","s3","s4","rps3","out"):
    p.add_argument("--"+k,required=True,type=Path)
args=p.parse_args()
dest=args.out
dest.mkdir(parents=True,exist_ok=True)
with tarfile.open(args.archive) as t:
    def read(n):
        return pd.read_csv(t.extractfile(n),sep="\t",compression="gzip" if n.endswith(".gz") else None)
    recruitment=read("combined_results/competitive_recruitment.tsv")
    cats=read("combined_results/recovery_categories.tsv")
    abundance=read("combined_results/MAG_abundance_long.tsv.gz")
    mapping=read("combined_results/MAG_abundance_comparison.tsv")
    lengths=read("reference/MAG_lengths.tsv").set_index("MAG").Length
    mag_s=read("combined_results/MAG_only_mapping_summary.tsv")
    asm_s=read("combined_results/assembly_mapping_summary.tsv")
    primary=recruitment.query("Identity==97 and MAPQ==0").set_index("Sample")
    samples=primary.index.tolist()
    assert len(samples)==19 and len(set(samples))==19
    assert len(recruitment)==76 and not recruitment.duplicated(["Sample","Identity","MAPQ"]).any()
    assert len(abundance)==19*565*4*2 and not abundance.duplicated(["Sample","MAG","Identity","MAPQ","Method"]).any()
    keys=["Sample","Identity","MAPQ"]
    assert mag_s.set_index(keys).Total_reads.sort_index().equals(asm_s.set_index(keys).Total_reads.sort_index())
    total=cats.groupby(keys)[["Reads","Aligned_bases"]].sum().sort_index()
    expected=asm_s.set_index(keys)[["Passing_reads","Passing_aligned_bases"]].sort_index()
    np.testing.assert_array_equal(total.to_numpy(),expected.to_numpy())
    parts=[]
    for sample in samples:
        x=read(f"summary/{sample}_cluster_recruitment.tsv")
        for (i,m),g in x.groupby(["Identity","MAPQ"]):
            suffix=f"ID{i}_MQ{m}"
            y=g[["Assigned_MAG","Category",f"Reads_{suffix}",f"Bases_{suffix}"]].rename(columns={f"Reads_{suffix}":"Reads",f"Bases_{suffix}":"Aligned_bases"}).copy()
            assert y[["Reads","Aligned_bases"]].notna().all().all()
            parts.append(y.assign(Sample=sample,Identity=i,MAPQ=m))
    clusters=pd.concat(parts,ignore_index=True)
    cluster_keys=keys+["Category"]
    linked=cats[cats.Category.isin(clusters.Category.unique())].groupby(cluster_keys)[["Reads","Aligned_bases"]].sum().sort_index()
    observed=clusters.groupby(cluster_keys)[["Reads","Aligned_bases"]].sum().sort_index()
    pd.testing.assert_frame_equal(linked,observed,check_dtype=False)
    sums=abundance.groupby(keys+["Method"]).Relative_abundance_pct.sum()
    np.testing.assert_allclose(sums,100)
    np.testing.assert_allclose(abundance.Aligned_bases/abundance.MAG.map(lengths),abundance.Mean_depth_proxy)

s3=pd.read_excel(args.s3,sheet_name="genome_quality").set_index("MAG")
s4=pd.read_excel(args.s4,sheet_name="S4_Ecological_Annotation",header=1).set_index("MAG")
original=s3[[f"{s} relative abundance (%)" for s in samples]].copy()
original.columns=samples
assert s4.index.is_unique and original.index.is_unique
assert set(s4.index)==set(original.index)==set(abundance.MAG)==set(lengths.index)
assert s4.Methanotroph.sum()==56 and s4.Sulfur_oxidizing_autotroph.sum()==68
np.testing.assert_allclose(original.sum(),100)
assert set(s4.Ecological_guild)=={"Methanotroph","Sulfur-oxidizing autotroph","Other autotroph","Other"}
guilds=s4.Ecological_guild
rows=[]; diagnostics=[]; dissimilarity=[]
def add_guilds(sample,identity,mapq,method,vec):
    for guild,ids in s4.groupby("Ecological_guild").groups.items():
        rows.append([sample,identity,mapq,method,guild,vec.reindex(ids).sum()])
def add_distances(identity,mapq,method,mat):
    # Same 18-sample subset as the main manuscript guild comparison.
    a=mat[[s for s in samples if s!="AnemPM22"]].reindex(s4.index)
    for level,z in [("MAG",a),("Strict guild",a.groupby(guilds).sum())]:
        x=np.sqrt(z/100)
        for s,t in combinations(x.columns,2):
            bc=(x[s]-x[t]).abs().sum()/(x[s]+x[t]).sum()
            dissimilarity.append([identity,mapq,method,level,s,t,bc])
for sample in samples:
    add_guilds(sample,97,0,"Original",original[sample])
add_distances(97,0,"Original",original)
for (identity,mapq,method),g in abundance.groupby(["Identity","MAPQ","Method"]):
    a=g.pivot(index="MAG",columns="Sample",values="Relative_abundance_pct").reindex(original.index)
    for sample in samples:
        x,y=original[sample],a[sample]
        add_guilds(sample,identity,mapq,method,y)
        diagnostics.append([sample,identity,mapq,method,(x-y).abs().sum()/(x+y).sum(),x.rank().corr(y.rank())])
    add_distances(identity,mapq,method,a)
guild=pd.DataFrame(rows,columns=keys+["Method","Guild","Pct"])
guild_wide=guild.pivot(index=keys+["Method"],columns="Guild",values="Pct").reset_index()
guild_wide["MOB_plus_SOB"]=guild_wide["Methanotroph"]+guild_wide["Sulfur-oxidizing autotroph"]
diag=pd.DataFrame(diagnostics,columns=keys+["Method","BC_to_original","Spearman_to_original"])
dist=pd.DataFrame(dissimilarity,columns=["Identity","MAPQ","Method","Level","Sample1","Sample2","Bray_Curtis"])
# Relative composition of aligned-base mass, NOT genome-length-normalized abundance.
mass=clusters.merge(s4[["Ecological_guild"]],left_on="Assigned_MAG",right_index=True,validate="many_to_one").groupby(keys+["Ecological_guild"]).Aligned_bases.sum().reset_index()
mass["Pct_cluster_bases"]=100*mass.Aligned_bases/mass.groupby(keys).Aligned_bases.transform("sum")
rp=pd.read_csv(args.rps3,sep="\t")
assert set(rp.Sample)==set(samples) and rp.Sample.is_unique
assert rp.AA.eq(99).all() and rp.NT.eq(97).all() and rp.Domain.eq("Bacteria").all()
markers=primary.join(rp.set_index("Sample")[["Direct_pct","Linked_pct","SingleM_pct"]])
corr_cols=["MAG_only_pct","Competitive_exact_MAG_pct","Competitive_MAG_cluster_pct","MAG_cluster_pct_of_passing","Direct_pct","Linked_pct","SingleM_pct"]
cor=markers[corr_cols].rank().corr()
# MAG124 case study: input read record percentages, no length normalization.
egg=[]
for sample in ["EGGPM35","EGGPM36"]:
    q=clusters.query("Sample==@sample and Identity==97 and MAPQ==0")
    k=q[q.Assigned_MAG.eq("MAG124")].groupby("Category").Reads.sum()
    b=q[q.Assigned_MAG.eq("MAG124")].Aligned_bases.sum()
    total=primary.loc[sample,"Total_reads"]
    exact=k.get("Exact_MAG",0)
    redundant=k.get("Redundant_bin",0)
    both=k.sum()
    aa=abundance.query("Sample==@sample and MAG=='MAG124' and Identity==97 and MAPQ==0").set_index("Method")
    egg.append([sample,100*exact/total,100*redundant/total,100*both/total,100*redundant/both,100*b/q.Aligned_bases.sum(),original.loc["MAG124",sample],aa.loc["MAG_only","Relative_abundance_pct"],aa.loc["Competitive_exact","Relative_abundance_pct"]])
eggs=pd.DataFrame(egg,columns=["Sample","Exact_pct_input","Redundant_pct_input","Cluster_pct_input","Redundant_pct_MAG124_reads","MAG124_pct_cluster_bases","Original_pct_MAG_catalogue","MAG_only_pct_MAG_catalogue","Competitive_exact_pct_MAG_catalogue"])
primary["Loss_exact_pp"]=primary.MAG_only_pct-primary.Competitive_exact_MAG_pct
primary["Loss_cluster_pp"]=primary.MAG_only_pct-primary.Competitive_MAG_cluster_pct
for name,df in {"recruitment_all_thresholds":recruitment,"primary_recruitment":primary.reset_index(),"recovery_categories":cats,"MAG_abundance_comparison":mapping,"guild_abundance":guild_wide,"original_comparison":diag,"pairwise_dissimilarity":dist,"cluster_guild_mass":mass,"marker_comparison":markers.reset_index(),"MAG124_case_study":eggs}.items():
    df.to_csv(dest/f"{name}.tsv",sep="\t",index=False)
cor.to_csv(dest/"marker_spearman.tsv",sep="\t")
dist.groupby(["Identity","MAPQ","Method","Level"]).Bray_Curtis.agg(["mean","median"]).to_csv(dest/"dissimilarity_summary.tsv",sep="\t")
# Preserve exact MAG membership and all normalized abundance matrices for traceability.
s4[["Ecological_guild","Methanotroph","Sulfur_oxidizing_autotroph","Domain","order"]].to_csv(dest/"MAG_guilds.tsv",sep="\t")
original.to_csv(dest/"original_MAG_abundance_pct.tsv",sep="\t")
abundance.to_csv(dest/"remapped_MAG_abundance.tsv.gz",sep="\t",index=False)
print("PASS: 19 samples, 76 mapping configurations, 565 MAGs; mapping and cluster totals reconcile.")
