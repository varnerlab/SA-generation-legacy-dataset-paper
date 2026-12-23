"""Regenerate the v2.3 figures from the complete records and original synthetic cohorts.

Run complete_visit_comparisons.jl first. Pass its output directory to this script.
The two scripts leave all historical outputs in code/data and code/figs intact.
"""
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

work = Path(sys.argv[1])
data = Path(__file__).resolve().parents[1] / "data"
sa = pd.read_csv(data / "synthetic_full_longitudinal.csv")
features = sa.columns.drop(["SyntheticID", "Visit"])
real = pd.read_csv(data / "cleaned_full_data.csv").groupby("SubjectID").filter(
    lambda g: sorted(g.Visit) == [1, 2, 3])
mvn = pd.read_csv(work / "mvn_visits.csv")
groups = ["uncomplicated", "pcos", "developed_pe"]
labels = ["Uncomplicated", "PCOS", "Developed PE"]
refs = [real[real.DevelopedPE != "Yes"], real[real.PCOS == "Yes"], real[real.DevelopedPE == "Yes"]]
gens = [pd.read_csv(data / f"synthetic_{g}_cohort.csv") for g in groups]
table = pd.read_csv(work / "complete_visit_subgroups.csv")
assert [len(g) for g in refs] == [54, 9, 15] and len(sa) == len(mvn) == 300
assert list(real.groupby("Visit").size()) == [23, 23, 23]
# Table 2 and Supplementary Table 14. Count a profile once across its three visits.
means = [frame.groupby("Visit")[features].mean() for frame in (real, sa)]
errors = (means[1] / means[0] - 1).abs()
assert (errors < .05).sum().sum() == 193
print("Median error of feature means", np.median(errors))
print("Table 2 (%)", (100*errors[["II","VIII","AT","Fbgn","TF Initiator Peak (nM)","TF Initiator ETP (nM·min)"]]).T.round(2))
checks = pd.read_csv(data / "convex_hull_results.csv").set_index("SyntheticID")
negative = (sa[features] < 0).any(axis=1).groupby(sa.SyntheticID).any()
pai = (sa[["PAI1", "PAI2"]] < 0).any(axis=1).groupby(sa.SyntheticID).any()
bio, mech = checks.BioPlausible, checks.MechInEnvelope
assert (negative.sum(), (negative & bio).sum(), (negative & bio & mech).sum()) == (91, 45, 19)
assert ((pai & bio).sum(), bio.sum(), mech.sum(), (bio & mech).sum()) == (24, 54, 41, 24)
print("Biological and strict checks", pd.crosstab(bio, mech))

blue, green, orange = "#2166a2", "#238356", "#cf541c"
visits = [blue, green, orange]
colors = [blue, "#c47a0a", "#b83841"]
peak, etp = "TF Initiator Peak (nM)", "TF Initiator ETP (nM·min)"
plt.rcParams.update({"font.size": 10, "axes.spines.right": False, "axes.spines.top": False,
                     "axes.linewidth": .7, "axes.edgecolor": "#51616e", "axes.axisbelow": True,
                     "axes.titleweight": "bold", "axes.titlesize": 11, "pdf.fonttype": 42,
                     "axes.grid": True, "grid.color": "#dce2e8", "grid.linewidth": .55,
                     "xtick.major.size": 3, "ytick.major.size": 3, "legend.frameon": False})


def save(name):
    plt.savefig(work / (name + ".pdf"), bbox_inches="tight", pad_inches=.08,
                metadata={"CreationDate": None})
    plt.close()


def key(color, label, symbol="o", fill=True):
    return Line2D([], [], linestyle="none", marker=symbol, ms=6, markeredgecolor=color,
                  markerfacecolor=color if fill else "none", label=label)


# Figure 1. Each point represents one visit, including three visits per patient.
fig, axes = plt.subplots(2, 2, figsize=(8, 6.3))
for ax, (x, y) in zip(axes.flat, [("AT", peak), ("VIII", peak), ("II", etp), ("AT", etp)]):
    for v, color in enumerate(visits, 1):
        for frame, filled in [(sa, False), (real, True)]:
            subset = frame[frame.Visit == v]
            ax.scatter(subset[x], subset[y], s=22 if filled else 16, alpha=.94 if filled else .52,
                       edgecolors="white" if filled else color, linewidth=.65,
                       facecolors=color if filled else "none", zorder=3 if filled else 2)
    ax.set_xlabel({"II": "Factor II", "VIII": "Factor VIII", "AT": "Antithrombin"}[x] + " (%)")
    ax.set_ylabel("Peak thrombin (nM)" if y == peak else "ETP (nM·min)")
fig.tight_layout(h_pad=1.2, w_pad=1.5)
fig.legend(handles=[key(c, f"Visit {i}") for i, c in enumerate(visits, 1)] +
           [key("black", "Real"), key("black", "Synthetic", fill=False)],
           loc="lower center", bbox_to_anchor=(.5, .99), ncol=5)
save("validate_bio_correlations")

# Figure 2. Ribbons show the sample standard deviation at each visit.
fig, axes = plt.subplots(2, 3, figsize=(9, 5.4))
for ax, f, label in zip(axes.flat, ["Fbgn", "VIII", "vWF", "VII", "II", "AT"],
                        ["Fibrinogen", "Factor VIII", "vWF", "Factor VII", "Factor II", "Antithrombin"]):
    for group, name, c, marker, line in [(real, "Real", blue, "o", "-"), (sa, "Synthetic", orange, "D", "--")]:
        agg = group.groupby("Visit")[f].agg(["mean", "std"])
        mu, sd = agg["mean"].values, agg["std"].values
        ax.fill_between([1, 2, 3], mu - sd, mu + sd, color=c, alpha=.15, lw=0)
        ax.plot([1, 2, 3], mu, marker=marker, ms=6 if group is real else 4, linewidth=1.5,
                color=c, label=name, linestyle=line)
    ax.set_title(label)
    ax.set_xticks([1, 2, 3], ["V1", "V2", "V3"])
    ax.set_ylabel({"Fbgn": "mg/dL", "vWF": "µg/mL"}.get(f, "% of reference"))
fig.tight_layout()
fig.legend(*axes[0, 0].get_legend_handles_labels(), ncol=2, loc="lower center", bbox_to_anchor=(.5, .99))
save("validate_pregnancy_progression")

# Figure 5. Use a common vertical scale and print both summaries below each assay.
fig, axes = plt.subplots(3, 1, figsize=(8.6, 8.35))
xx = np.arange(8)
short = ["FVIII", "vWF", "FIX", "FV", "α₂-AP", "FVII", "Fbgn", "Plgn"]
for ax, group, label, color, ref, gen in zip(axes, groups, labels, colors, refs, gens):
    info = table[table.Group == group]
    cols = info.Assay.to_list()
    assert np.allclose(abs(gen[cols].mean() / ref[cols].mean() - 1), info.MRE)
    for df, shift, alpha, desc in [(ref, -.19, 1, "Real"), (gen, .19, .45, "Synthetic")]:
        ax.bar(xx + shift, df[cols].mean(), .36, color=color, alpha=alpha, label=desc,
               yerr=df[cols].std(), error_kw={"elinewidth": .95, "capsize": 2, "ecolor": "#24374a"})
    ax.set_xticks(xx, short)
    ax.set(xlim=(-.55, 7.55), ylim=(0, 510), yticks=[0, 150, 300, 450], ylabel="Mean")
    ax.xaxis.grid(False)
    ax.set_title(f"{label}   ({len(ref)//3} patients, {len(ref)} visits)", loc="left", pad=8)
    ax.legend(ncol=2, loc="lower right", bbox_to_anchor=(1, 1), borderaxespad=0)
    for x, err, freq in zip(xx, info.MRE, info.Fraction):
        ax.text(x, -.26, f"{100*err:.1f}%", transform=ax.get_xaxis_transform(), ha="center", fontsize=10)
        ax.text(x, -.385, f"{100*freq:.1f}%", transform=ax.get_xaxis_transform(), ha="center",
                color="#ac262e" if freq < .9 else "#145e49", weight="bold" if freq < .9 else "normal")
    for y, title in [(-.26, "MRE"), (-.385, "p > 0.05")]:
        ax.text(-.01, y, title, transform=ax.transAxes, ha="right", fontsize=10)
fig.subplots_adjust(hspace=.83, left=.11, right=.995, top=.95, bottom=.10)
save("validate_conditioned_features_v2")

# Supplementary Figure 2. Standardize each feature and visit within each cohort.
fig, ax = plt.subplots(figsize=(6.4, 3.45))
for df, label, color, marker in [(real, "Real", blue, "o"), (sa, "SA", orange, "D"), (mvn, "MVN", green, "^")]:
    x = np.hstack([df[df.Visit == v].sort_values("SubjectID" if df is real else "SyntheticID")[features].values
                   if df is not mvn else df[df.Visit == v][features].values for v in range(1, 4)])
    sd = x.std(axis=0, ddof=1)
    z = (x - x.mean(axis=0)) / np.where(sd < 1e-12, 1, sd)
    ev = np.linalg.svd(z, compute_uv=False)**2 / (len(z) - 1)
    print(label, "rank", np.linalg.matrix_rank(z), "tail", ev[22:].sum()/ev.sum())
    ev = np.pad(ev, (0, z.shape[1] - len(ev)))  # include the zero eigenvalues omitted by the thin SVD
    n = 40
    ax.plot(np.arange(1, n+1), np.maximum(ev[:n], 1e-14), color=color, marker=marker,
            markersize=4, lw=1.5, label=label)
for v in [18.5, 22.5]:
    ax.axvline(v, color="#556575", linestyle="--", lw=1)
ax.set(yscale="log", xlim=(.5,40.5), ylim=(3e-15,200), xlabel="Component", ylabel="Eigenvalue",
       yticks=[1e-14,1e-10,1e-6,1e-2,1e2], xticks=[1,5,10,15,18,22,25,30,35,40])
ax.axvspan(22.5, 40.5, color=green, alpha=.055)
ax.legend(loc="lower left")
save("validate_eigenvalue_spectrum")

# Project all visits on axes estimated from the 69 complete-cohort rows.
center = real[features].mean()
scale = real[features].std()
_, singular, basis = np.linalg.svd(((real[features]-center)/scale).values, full_matrices=False)
variance = 100 * singular[:2]**2 / (singular**2).sum()
axes_labels = [f"PC{i} ({v:.1f}%)" for i, v in enumerate(variance, 1)]
print(axes_labels)


def project(df, visit=None):
    subset = df if visit is None else df[df.Visit == visit]
    return ((subset[features]-center)/scale).values @ basis[:2].T


# Supplementary Figures 3 and 4. The open PCOS rings show overlap with outcome groups.
for pooled in [True, False]:
    fig, axes = plt.subplots(1, 1 if pooled else 3, figsize=(5.8, 4.3) if pooled else (10.5, 3.4),
                             squeeze=False, sharex=True, sharey=True)
    for ax, visit in zip(axes.flat, [None] if pooled else [1, 2, 3]):
        for j in [0, 1, 2]:
            ax.scatter(*project(gens[j], visit).T, s=13, marker=["o","^","D"][j], color=colors[j], alpha=.26, lw=0)
        for j in [0, 2, 1]:
            ax.scatter(*project(refs[j], visit).T, s=78 if j==1 else 26, marker=["o","o","D"][j],
                       edgecolors=colors[j] if j==1 else "#142531", facecolors="none" if j==1 else colors[j],
                       linewidth=1.6 if j==1 else .6)
        if visit:
            ax.set_title(f"Visit {visit}")
        ax.set_xlabel(axes_labels[0])
    axes[0,0].set_ylabel(axes_labels[1])
    fig.tight_layout()
    fig.legend(handles=[key(colors[i], labels[i], ["o","o","D"][i], i!=1) for i in range(3)],
               ncol=3, loc="lower center", bbox_to_anchor=(.5, .98))
    save("validate_conditioned_pca" + ("" if pooled else "_by_visit"))

# Supplementary Figure 8. Each column compares the same 23 visits to both synthetic sets.
fig, axes = plt.subplots(2, 3, figsize=(9.2, 5.6), sharex=True, sharey=True)
for i, (df, title, marker) in enumerate([(sa, "SA", "o"), (mvn, "MVN", "D")]):
    for v, color in enumerate(visits, 1):
        ax = axes[i, v-1]
        ref, gen = project(real, v), project(df, v)
        print(title, v, "total PC1 and PC2 variance, real and synthetic", *(z.var(0, ddof=1).sum() for z in [ref, gen]))
        ax.scatter(*gen.T, s=20, c=color, marker=marker, alpha=.37, lw=0)
        ax.scatter(*ref.T, s=26, marker="o", facecolor=color, edgecolor="#142531", lw=.85)
        if i == 0:
            ax.set_title(f"Visit {v}")
        if v == 1:
            ax.set_ylabel(title + "     " + axes_labels[1])
        if i == 1:
            ax.set_xlabel(axes_labels[0])
fig.tight_layout()
save("sa_vs_mvn_pca_by_visit_v2")
