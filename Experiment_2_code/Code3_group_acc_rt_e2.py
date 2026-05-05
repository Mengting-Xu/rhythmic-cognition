import os
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.patches import Rectangle

# Paths
current_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "Experiment_2_data", "beh_data"))
clean_dir = os.path.join(current_dir, "clean_data")
final_results_dir = os.path.join(current_dir, "results_e2")
os.makedirs(final_results_dir, exist_ok=True)

# Settings
exclude_iDSi = {3, 11}
subject_dirs = sorted([f.replace("_clean.csv", "") for f in os.listdir(clean_dir) if f.startswith("obs_") and f.endswith("_clean.csv") and int(f.split("_")[1]) not in exclude_iDSi], key=lambda d: int(d.split("_")[1]))
cond_order = ["same_symbols", "same_side_diff_symbols", "different_sides"]
abbr_labels = {"same_symbols": "same-sym", "same_side_diff_symbols": "same-side-dif-sym", "different_sides": "dif-sides"}
colors = {"same_symbols": (46 / 255, 90 / 255, 167 / 255), "same_side_diff_symbols": (134 / 255, 197 / 255, 255 / 255), "different_sides": (255 / 255, 166 / 255, 43 / 255)}
cond_palette = {k: colors[k] for k in cond_order}

# Plot style
mpl.rcParams["font.family"] = "sans-serif"
mpl.rcParams["font.sans-serif"] = ["Arial"]
mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42
mpl.rcParams["savefig.transparent"] = True
sns.set(style="white")
TICK_FONTSIZE = 10
LABEL_FONTSIZE = 12
TITLE_FONTSIZE = 12


def categorize_instr_type(instr_type):
    """Map instruction type to condition label."""
    v = int(instr_type)
    if v in [0, 1, 2, 3]: return "same_symbols"
    if v in [4, 5, 6, 7]: return "same_side_diff_symbols"
    if 8 <= v <= 15: return "different_sides"
    return "unknown"


def load_subject_level_data():
    """Load clean trial files and compute subject-level accuracy and RT by condition."""
    rows = []
    for subject in subject_dirs:
        clean_path = os.path.join(clean_dir, f"{subject}_clean.csv")
        df = pd.read_csv(clean_path, sep=";", encoding="utf-8-sig")
        df["resptime"] = pd.to_numeric(df["resptime"], errors="coerce")
        df["respcorrect"] = pd.to_numeric(df["respcorrect"], errors="coerce")
        df["condition"] = df["instr_type"].apply(categorize_instr_type)
        df = df[df["condition"].isin(cond_order)].copy()
        for cond, g in df.groupby("condition", observed=False):
            rows.append({"subject": subject, "sub_id": int(subject.split("_")[1]), "condition": cond, "acc_pct": g["respcorrect"].mean() * 100, "rt_ms": g["resptime"].mean() * 1000})
    return pd.DataFrame(rows).sort_values(["sub_id", "condition"]).reset_index(drop=True)


def raincloud_half(ax, data, y_col, title, ylabel, ylims=None, violin_width=0.8, mask_fudge=0.03, box_shift=0.22, box_width=0.22, jitter_sd=0.035, point_shift=0.22, point_size=36, point_alpha=0.55, box_edge_width=1, median_width=1, mean_line_style="--"):
    """Draw a half-raincloud plot."""
    if ylims is not None: ax.set_ylim(*ylims)
    sns.violinplot(data=data, x="condition", y=y_col, order=cond_order, palette=cond_palette, cut=0, inner=None, width=violin_width, linewidth=0, ax=ax, zorder=1)
    ymin, ymax = ax.get_ylim()
    for i, _ in enumerate(cond_order): ax.add_patch(Rectangle((i, ymin), violin_width / 2 + mask_fudge, ymax - ymin, facecolor="white", edgecolor="none", zorder=2, transform=ax.transData))

    for i, cond in enumerate(cond_order):
        ys = data.loc[data["condition"] == cond, y_col].dropna().values
        if len(ys) == 0: continue
        bp = ax.boxplot(ys, positions=[i + box_shift], widths=box_width, vert=True, patch_artist=True, manage_ticks=False, showfliers=False, zorder=3)
        for box in bp["boxes"]:
            box.set_facecolor("none"); box.set_edgecolor(colors[cond]); box.set_linewidth(box_edge_width); box.set_zorder(3)
        for item in bp["whiskers"] + bp["caps"]:
            item.set_color(colors[cond]); item.set_linewidth(box_edge_width); item.set_zorder(3)
        for median in bp["medians"]:
            median.set_color(colors[cond]); median.set_linewidth(median_width); median.set_zorder(3)
        y_mean = float(np.nanmean(ys))
        ax.hlines(y=y_mean, xmin=i + box_shift - box_width / 2, xmax=i + box_shift + box_width / 2, colors=colors[cond], linestyles=mean_line_style, linewidth=box_edge_width, zorder=3.2)

    rng = np.random.default_rng(42)
    for i, cond in enumerate(cond_order):
        ys = data.loc[data["condition"] == cond, y_col].dropna().values
        if len(ys) == 0: continue
        xs = i + point_shift + rng.normal(0, jitter_sd, size=len(ys))
        ax.scatter(xs, ys, s=point_size, alpha=point_alpha, color=colors[cond], edgecolor="none", zorder=4)

    ax.set_title(title, fontsize=TITLE_FONTSIZE, fontweight="bold")
    ax.set_xlabel("")
    ax.set_ylabel(ylabel, fontsize=LABEL_FONTSIZE)
    ax.set_xticks(range(len(cond_order)))
    ax.set_xticklabels([abbr_labels[c] for c in cond_order], fontsize=TICK_FONTSIZE)
    ax.tick_params(axis="both", labelsize=TICK_FONTSIZE, width=0.5)
    ax.spines["right"].set_visible(False)
    ax.spines["top"].set_visible(False)
    ax.spines["left"].set_linewidth(0.5)
    ax.spines["bottom"].set_linewidth(0.5)
    ax.yaxis.set_ticks_position("left")
    ax.xaxis.set_ticks_position("bottom")
    ax.grid(False)
    plt.tight_layout()


data_long = load_subject_level_data()
data_long.to_csv(os.path.join(final_results_dir, "group_acc_rt_subject_level_e2.csv"), index=False, encoding="utf-8-sig")

fig, ax = plt.subplots(figsize=(5, 4.2))
raincloud_half(ax, data_long, "acc_pct", "Accuracy by condition", "Accuracy (%)", ylims=(40, 100), violin_width=0.9, box_shift=0.22, box_width=0.22, jitter_sd=0.035, point_shift=0.22, point_size=32, point_alpha=0.45)
plt.savefig(os.path.join(final_results_dir, "accuracy_raincloud_half.pdf"), format="pdf", bbox_inches="tight")
plt.show()

fig, ax = plt.subplots(figsize=(5, 4.2))
raincloud_half(ax, data_long, "rt_ms", "Response Time by condition", "Response Time (ms)", ylims=(350, 850), violin_width=0.9, box_shift=0.22, box_width=0.22, jitter_sd=0.035, point_shift=0.22, point_size=32, point_alpha=0.45)
ax.set_yticks(np.arange(350, 851, 100))
plt.savefig(os.path.join(final_results_dir, "rt_raincloud_half.pdf"), format="pdf", bbox_inches="tight")
plt.show()

