
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
data = root / "source_data"
figdir = root / "figures"
figdir.mkdir(exist_ok=True)
def load(name):
    return pd.read_csv(data / f"{name}.tsv", sep="\t")
r = load("primary_recruitment")
samples = r.Sample.tolist()
x = np.arange(len(samples))
def sample_axis(ax):
    ax.set_xticks(x, samples, rotation=55, ha="right")
    ax.set_xlim(-.6, len(samples)-.4)
def save(fig, ax, name):
    ax.spines[["top","right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(figdir / (name + ".svg"))
    fig.savefig(figdir / (name + ".png"), dpi=300)
    plt.close(fig)

fig, ax = plt.subplots(figsize=(10,4))
for col, label, marker in [
    ("MAG_only_pct","MAG-only reference","o"),
    ("Competitive_exact_MAG_pct","Exact MAG contigs","s"),
    ("Competitive_MAG_cluster_pct","MAG-cluster contigs","^")]:
    ax.plot(x,r[col],marker=marker,linestyle="none",label=label,ms=5)
for j,row in r.iterrows():
    ax.vlines(j,row.Competitive_exact_MAG_pct,row.MAG_only_pct,alpha=.18)
sample_axis(ax)
ax.set_ylabel("Input read records (%)")
ax.set_ylim(0,100)
ax.legend(frameon=False,ncol=3,loc="upper center")
save(fig,ax,"A_recruitment_comparison")

fig,ax=plt.subplots(figsize=(10,4.5))
bottom=np.zeros(len(r))
for col,label in [
    ("Competitive_exact_MAG_pct","Exact MAG"),
    ("Competitive_redundant_bin_pct","Redundant bin"),
    ("Competitive_representative_nonexact_pct","Other representative-bin contig"),
    ("Competitive_excluded_bin_pct","Excluded bin"),
    ("Competitive_remaining_assembly_pct","Remaining assembly"),
    ("Unmapped_or_filtered_pct","Unmapped / filtered")]:
    if r[col].sum()==0:
        continue
    ax.bar(x,r[col],bottom=bottom,width=.78,label=label)
    bottom+=r[col].to_numpy()
sample_axis(ax)
ax.set_ylabel("Input read records (%)")
ax.set_ylim(0,100)
ax.legend(loc="upper center",bbox_to_anchor=(.5,1.19),frameon=False,ncol=3)
save(fig,ax,"B_recruitment_partition")

m=load("marker_comparison")
fig,ax=plt.subplots(figsize=(5.7,4.7))
for col,label,marker in [
    ("SingleM_pct","SingleM, MAG-linked","o"),
    ("Linked_pct","rpS3, MAG-cluster-linked","^")]:
    rho=m.MAG_cluster_pct_of_passing.rank().corr(m[col].rank())
    ax.scatter(m.MAG_cluster_pct_of_passing,m[col],label=f"{label} ($r_s$ = {rho:.2f})",marker=marker,s=42,alpha=.85)
ax.set(xlim=(0,100),ylim=(0,100),xlabel="MAG-cluster recruitment (% of passing reads)",ylabel="Bacterial marker representation (%)")
ax.legend(frameon=False,loc="lower right",fontsize=9)
save(fig,ax,"C_marker_comparison")

d=load("original_comparison").query("Identity==97 and MAPQ==0")
fig,ax=plt.subplots(figsize=(10,4))
for method,label,marker in [
    ("MAG_only","MAG-only remapping","o"),
    ("Competitive_exact","Competitive exact-MAG remapping","s")]:
    g=d[d.Method.eq(method)].set_index("Sample").loc[samples]
    ax.plot(x,g.BC_to_original,marker=marker,linestyle="none",label=label,ms=5)
sample_axis(ax)
ax.set(ylabel="Bray–Curtis dissimilarity\nto original MAG profile",ylim=(0,1))
ax.legend(frameon=False,ncol=2)
save(fig,ax,"D_abundance_change")

g=load("guild_abundance").query("Identity==97 and MAPQ==0")
fig,ax=plt.subplots(figsize=(10,4))
for method,label,marker in [
    ("Original","Original ATLAS","o"),
    ("MAG_only","MAG-only remapping","s"),
    ("Competitive_exact","Competitive exact-MAG remapping","^")]:
    y=g[g.Method.eq(method)].set_index("Sample").loc[samples]
    ax.plot(x,y.MOB_plus_SOB,marker=marker,linestyle="none",label=label,ms=5)
sample_axis(ax)
ax.set(ylabel="Methanotrophs + sulfur-oxidizing autotrophs\n(% of MAG relative abundance)",ylim=(0,100))
ax.legend(frameon=False,ncol=3,fontsize=9)
save(fig,ax,"E_primary_producers")

e=load("MAG124_case_study")
fig,ax=plt.subplots(figsize=(4.8,4.5))
xx=np.arange(len(e))
ax.bar(xx,e.Exact_pct_input,label="Exact MAG124 contigs",width=.55)
ax.bar(xx,e.Redundant_pct_input,bottom=e.Exact_pct_input,label="Redundant MAG124-bin contigs",width=.55)
ax.set_xticks(xx,e.Sample)
ax.set_ylabel("Input read records (%)")
ax.set_ylim(0,max(e.Cluster_pct_input)*1.4)
ax.legend(frameon=False,loc="upper center",fontsize=9)
save(fig,ax,"F_MAG124_recruitment")

fig,ax=plt.subplots(figsize=(6.6,4.1))
v=load("dissimilarity_summary").query("Identity==97 and MAPQ==0")
methods=["Original","MAG_only","Competitive_exact"]
for j,level in enumerate(["MAG","Strict guild"]):
    y=v[v.Level.eq(level)].set_index("Method").loc[methods]
    ax.bar(np.arange(3)+(j-.5)*.34,y["mean"],width=.34,label=level)
ax.set_xticks(np.arange(3),["Original ATLAS","MAG-only\nremapping","Competitive\nexact-MAG"])
ax.set(ylabel="Mean Hellinger–Bray–Curtis dissimilarity",ylim=(0,1))
ax.legend(frameon=False)
save(fig,ax,"G_functional_dissimilarity_descriptive")

fig,ax=plt.subplots(figsize=(7.2,4.3))
q=load("recruitment_all_thresholds")
conditions=[(97,0),(99,0),(97,20),(99,20)]
labels=[f"{i}% / {m}" for i,m in conditions]
for k,(col,label,mark) in enumerate([
    ("MAG_only_pct","MAG-only","o"),
    ("Competitive_exact_MAG_pct","Exact MAG","s"),
    ("Competitive_MAG_cluster_pct","MAG-cluster","^"),
    ("Competitive_total_pct","All assembled contigs","D")]):
    values=[q[(q.Identity==i)&(q.MAPQ==m)][col].median() for i,m in conditions]
    ax.scatter(np.arange(4)+(k-1.5)*.15,values,marker=mark,s=55,label=label)
ax.set_xticks(range(4),labels)
ax.set(xlabel="Identity threshold / minimum MAPQ",ylabel="Median input read recruitment (%)",ylim=(0,100))
ax.legend(frameon=False,ncol=2,fontsize=9,loc="upper right")
save(fig,ax,"H_mapping_sensitivity")
