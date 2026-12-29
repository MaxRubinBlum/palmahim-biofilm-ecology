from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
p = pd.read_csv(root / "descriptive_pairwise_data.tsv", sep="\t")
long = pd.concat([p.rename(columns={"sample1":"sample"})[["panel","sample","hellinger_bray"]],
                  p.rename(columns={"sample2":"sample"})[["panel","sample","hellinger_bray"]]])
means = long.groupby(["panel","sample"], sort=True).hellinger_bray.mean().reset_index()
keys = ["taxonomic","original_guild","original_primary"]
labels = ["MAG\ncomposition","Ecological\nguilds","Primary\nproduction"]
values = [means.loc[means.panel == k, "hellinger_bray"].to_numpy() for k in keys]
assert all(len(v) == 18 for v in values)
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,
                     "pdf.fonttype":42,"svg.fonttype":"none"})
fig, ax = plt.subplots(figsize=(4.4, 4.2))
fig.subplots_adjust(left=.19,right=.98,bottom=.18,top=.97)
ax.boxplot(values, positions=[1,2,3], widths=.55, showfliers=False,
           showmeans=False, medianprops={"linewidth":1.4})
for i, v in enumerate(values,1):
    jitter = np.linspace(-.11,.11,len(v))
    ax.scatter(i+jitter,v,s=15,alpha=.75,zorder=3)
    ax.scatter(i,np.mean(v),s=35,marker="D",zorder=4)
    ax.text(i+.34,np.mean(v),f"{np.mean(v):.3f}",fontsize=8,va="center")
ax.set_xticks([1,2,3],labels)
ax.set_xlim(.5,3.75)
ax.set_ylim(0,.82)
ax.set_ylabel("Mean Bray–Curtis dissimilarity")
ax.spines[["top","right"]].set_visible(False)
ax.grid(axis="y",alpha=.2,linewidth=.6)
ax.set_axisbelow(True)
for ext in ("pdf","svg","png"):
    fig.savefig(root / f"Figure_S3_descriptive.{ext}",dpi=400,bbox_inches="tight",pad_inches=.12)
plt.close(fig)
