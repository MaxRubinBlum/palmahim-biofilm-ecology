from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
d = pd.read_csv(root / "null_plot_data.tsv", sep="\t")
tax = pd.read_csv(root / "taxonomic_reference.tsv", sep="\t").taxonomic.iloc[0]

panels = [
    ("original_guild", "Original four guilds"),
    ("original_primary", "Original primary-production traits"),
    ("revised_primary_core", "Revised primary production (core)"),
    ("revised_primary_inclusive", "Revised primary production (inclusive)"),
    ("metabolic_core", "Six metabolic traits (core)"),
    ("metabolic_inclusive", "Six metabolic traits (inclusive)"),
]
schemes = [
    ("global", "Unrestricted shuffle"),
    ("domain_abundance", "Domain × abundance"),
    ("within_order", "Within order"),
]
assert len(d) == 18
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                     "pdf.fonttype": 42, "svg.fonttype": "none"})
fig, ax = plt.subplots(figsize=(7.5, 4.65))
fig.subplots_adjust(left=.35, right=.97, top=.77, bottom=.15)
y = np.arange(len(panels))[::-1]
for (scheme, label), offset in zip(schemes, [.12, -.10, -.32]):
    z = d[d["null"] == scheme].set_index("panel").loc[[k for k, _ in panels]]
    mean = z["null_mean"].to_numpy()
    lo = z["null_q025"].to_numpy()
    hi = z["null_q975"].to_numpy()
    ax.errorbar(mean, y + offset, xerr=np.array([mean-lo, hi-mean]),
                fmt="o", markersize=3.8, capsize=2.2, elinewidth=1.3,
                label=label, zorder=2)
obs = d[d["null"] == "global"].set_index("panel").loc[[k for k, _ in panels], "observed"]
ax.scatter(obs, y + .34, marker="D", s=27, label="Observed", zorder=4)
ax.set_yticks(y, [name for _, name in panels])
ax.set_ylim(-.52, len(panels)-.42)
ax.set_xlim(.035,.19)
ax.set_xticks([.04,.06,.08,.10,.12,.14,.16,.18])
ax.set_xlabel("Mean Bray–Curtis dissimilarity (Hellinger-transformed profiles)")
ax.tick_params(axis="y", length=0, pad=9)
ax.spines[["top","right","left"]].set_visible(False)
ax.grid(axis="x", alpha=.2, linewidth=.6)
ax.set_axisbelow(True)
handles, labels = ax.get_legend_handles_labels()
idx = [labels.index(x) for x in ["Observed", "Unrestricted shuffle", "Domain × abundance", "Within order"]]
ax.legend([handles[i] for i in idx], [labels[i] for i in idx], loc="lower left",
          bbox_to_anchor=(0,1.015), frameon=False, ncol=2, fontsize=8.5,
          columnspacing=1.5, handlelength=2.3, borderaxespad=0)
fig.text(.35,.955, f"Observed MAG-level mean: {tax:.3f} (outside plotted range)",
         fontsize=9, va="top")
fig.text(.35,.910, "Null means and central 95% permutation intervals", fontsize=9, va="top")
for ext in ("pdf", "svg", "png"):
    fig.savefig(root / f"Figure_S3_revised.{ext}", dpi=400, bbox_inches="tight", pad_inches=.12)
plt.close(fig)
