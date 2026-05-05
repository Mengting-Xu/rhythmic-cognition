import os
import glob
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# Paths
base_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'Experiment_2_data', 'beh_data')
clean_dir = os.path.join(base_dir, 'clean_data')
result_dir = os.path.join(base_dir, 'results_e2')
os.makedirs(result_dir, exist_ok=True)
subgroup_file = os.path.join(result_dir, 'acc_peak_subgroup_assignment_e2.csv')

# General settings
cond_names = ['same_symbols', 'same_side_diff_symbols', 'different_sides']
cond_short = ['same-sym', 'same-side-dif-sym', 'dif-sides']
group_order = ['high', 'low']
cond_color = {
    'same_symbols_high': np.array([29, 63, 122]) / 255,
    'same_symbols_low': np.array([106, 143, 205]) / 255,
    'same_side_diff_symbols_high': np.array([95, 169, 230]) / 255,
    'same_side_diff_symbols_low': np.array([176, 217, 252]) / 255,
    'different_sides_high': np.array([238, 137, 54]) / 255,
    'different_sides_low': np.array([255, 205, 105]) / 255
}


def ezdiff(rt, correct, s=1.0):
    """Estimate EZ-DDM parameters from RT and accuracy."""
    if np.sum(correct == 1) == 0:
        correct = np.zeros(len(correct))
        correct[0] = 1

    logit = lambda p: np.log(p / (1 - p))
    pc = np.mean(correct)

    if pc == 1.0:
        pc = 1 - 1 / (2 * len(correct))
    if pc == 0.5:
        pc = 0.5 + 1 / (2 * len(correct))

    mrt = np.mean(rt[correct == 1])
    vrt = np.var(rt[correct == 1])

    r = (logit(pc) * (((pc ** 2) * logit(pc)) - pc * logit(pc) + pc - 0.5)) / vrt
    v = np.sign(pc - 0.5) * s * (r ** 0.25)
    a = (s ** 2 * logit(pc)) / v
    y = (-1 * v * a) / (s ** 2)
    mdt = (a / (2 * v)) * ((1 - np.exp(y)) / (1 + np.exp(y)))
    ter = mrt - mdt

    return a, v, ter


def categorize_instr_type(instr_type):
    """Map instruction type to condition label."""
    value = int(instr_type)
    if value in [0, 1, 2, 3]:
        return 'same_symbols'
    if value in [4, 5, 6, 7]:
        return 'same_side_diff_symbols'
    if 8 <= value <= 15:
        return 'different_sides'
    return 'unknown'


# Load subgroup labels
subgroup_df = pd.read_csv(subgroup_file)
subgroup_df['subject'] = subgroup_df['subject'].astype(str)
subgroup_df['subgroup'] = subgroup_df['subgroup'].astype(str)
subgroup_df = subgroup_df[['subject', 'subgroup']].copy()

# Load clean trial files
all_trials = []
for file_path in sorted(glob.glob(os.path.join(clean_dir, 'obs_*_clean.csv'))):
    df = pd.read_csv(file_path, sep=';')
    df['subject'] = os.path.basename(file_path).replace('_clean.csv', '')
    df['condition'] = df['instr_type'].apply(categorize_instr_type)
    df['resptime'] = pd.to_numeric(df['resptime'])
    df['respcorrect'] = pd.to_numeric(df['respcorrect'])
    df = df[df['condition'] != 'unknown'].copy()
    df = df[(df['resptime'] > 0.2) & (df['resptime'] < 3)].copy()
    all_trials.append(df[['subject', 'condition', 'resptime', 'respcorrect']])

trial_df = pd.concat(all_trials, ignore_index=True)
trial_df = trial_df.merge(subgroup_df, on='subject', how='inner')
trial_df['condition'] = pd.Categorical(trial_df['condition'], categories=cond_names, ordered=True)
trial_df['subgroup'] = pd.Categorical(trial_df['subgroup'], categories=group_order, ordered=True)

# Compute EZ-DDM parameters
rows = []
for (subject, subgroup, condition), group_df in trial_df.groupby(['subject', 'subgroup', 'condition'], observed=False):
    rt = group_df['resptime'].to_numpy(dtype=float)
    correct = group_df['respcorrect'].to_numpy(dtype=float)
    a, v, ter = ezdiff(rt, correct)
    rows.append({
        'subject': subject,
        'subgroup': subgroup,
        'condition': condition,
        'a': a,
        'v': v,
        't': ter,
        'acc_mean': correct.mean(),
        'rt_mean': rt.mean(),
        'n_trials': len(group_df)
    })

ddm_long = pd.DataFrame(rows)
ddm_long['condition'] = pd.Categorical(ddm_long['condition'], categories=cond_names, ordered=True)
ddm_long['subgroup'] = pd.Categorical(ddm_long['subgroup'], categories=group_order, ordered=True)
ddm_long = ddm_long.sort_values(['subject', 'condition']).reset_index(drop=True)
ddm_long[['subject', 'subgroup', 'condition', 'a', 'v', 't', 'acc_mean', 'rt_mean', 'n_trials']].to_csv(
    os.path.join(result_dir, 'ez_ddm_for_lmm_e2.csv'), index=False
)

# Summary for plots
summary = ddm_long.groupby(['subgroup', 'condition'], observed=False)[['a', 'v', 't']].agg(['mean', 'std', 'count']).reset_index()
summary.columns = ['subgroup', 'condition', 'mean_a', 'std_a', 'count_a', 'mean_v', 'std_v', 'count_v', 'mean_t', 'std_t', 'count_t']
summary['sem_a'] = summary['std_a'] / np.sqrt(summary['count_a'])
summary['sem_v'] = summary['std_v'] / np.sqrt(summary['count_v'])
summary['sem_t'] = summary['std_t'] / np.sqrt(summary['count_t'])

# Plot subgroup patterns
marker_map = {'high': 'v', 'low': 'o'}
edge_color_map = {'high': np.array([0, 0, 0]), 'low': np.array([0.35, 0.35, 0.35])}
x_base = np.array([1, 2, 3])
x_offset = {'high': -0.18, 'low': 0.18}
x_tick_pos = [
    x_base[0] + x_offset['high'], x_base[0] + x_offset['low'],
    x_base[1] + x_offset['high'], x_base[1] + x_offset['low'],
    x_base[2] + x_offset['high'], x_base[2] + x_offset['low']
]
x_tick_lab = ['high', 'low', 'high', 'low', 'high', 'low']

scatter_jitter = 0.15
scatter_size = 40
scatter_alpha = 0.35
line_width_mean = 1.8
line_width_err = 1.8
mean_marker_size = 65
mean_marker_edge_width = 1.8
axis_line_width = 0.5
tick_length = 3
tick_label_size = 9
ylabel_size = 10
title_size = 11
cond_text_size = 9

param_info = [
    ('a', 'mean_a', 'sem_a', 'Boundary separation by subgroup', 'Boundary separation (a.u.)', [0.5, 1.1], [0.5, 0.7, 0.9, 1.1]),
    ('v', 'mean_v', 'sem_v', 'Drift rate by subgroup', 'Drift rate (a.u.)', [-1, 4], [-1, 0, 1, 2, 3, 4]),
    ('t', 'mean_t', 'sem_t', 'Non-decision time by subgroup', 'Non-decision time (a.u.)', [0.2, 0.7], [0.2, 0.3, 0.4, 0.5, 0.6, 0.7])
]

fig, axes = plt.subplots(3, 1, figsize=(4, 9), facecolor='white')

for ax, (param, mean_col, sem_col, panel_title, y_label, y_lim, y_ticks) in zip(axes, param_info):
    ax.set_facecolor('white')

    for subgroup in group_order:
        edge_color = edge_color_map[subgroup]
        marker_shape = marker_map[subgroup]
        mean_y = []

        for cond in cond_names:
            idx = (summary['subgroup'] == subgroup) & (summary['condition'] == cond)
            mean_y.append(summary.loc[idx, mean_col].iloc[0])

        mean_y = np.array(mean_y, dtype=float)
        ax.plot(x_base + x_offset[subgroup], mean_y, '-', color=edge_color, linewidth=line_width_mean)

        for i, cond in enumerate(cond_names):
            fill_color = cond_color[f'{cond}_{subgroup}']
            x_center = x_base[i] + x_offset[subgroup]
            y = ddm_long.loc[(ddm_long['subgroup'] == subgroup) & (ddm_long['condition'] == cond), param].to_numpy()

            rng = np.random.default_rng(100 + 10 * (0 if subgroup == 'high' else 1) + i)
            x = x_center + (rng.random(len(y)) - 0.5) * scatter_jitter

            ax.scatter(
                x, y,
                s=scatter_size,
                marker=marker_shape,
                facecolor=fill_color,
                edgecolor='none',
                alpha=scatter_alpha
            )

            idx = (summary['subgroup'] == subgroup) & (summary['condition'] == cond)
            this_mean = summary.loc[idx, mean_col].iloc[0]
            this_sem = summary.loc[idx, sem_col].iloc[0]

            ax.errorbar(
                x_center,
                this_mean,
                yerr=this_sem,
                color=edge_color,
                linestyle='none',
                linewidth=line_width_err,
                capsize=0
            )

            ax.scatter(
                x_center,
                this_mean,
                s=mean_marker_size,
                marker=marker_shape,
                facecolor=fill_color,
                edgecolor=edge_color,
                linewidth=mean_marker_edge_width,
                zorder=5
            )

    ax.set_xlim(0.5, 3.5)
    ax.set_ylim(y_lim)
    ax.set_yticks(y_ticks)
    ax.set_xticks(x_tick_pos)
    ax.set_xticklabels(x_tick_lab, fontsize=tick_label_size)
    ax.set_ylabel(y_label, fontsize=ylabel_size)
    ax.set_title(panel_title, fontsize=title_size, fontweight='bold')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_linewidth(axis_line_width)
    ax.spines['bottom'].set_linewidth(axis_line_width)
    ax.tick_params(
        axis='both',
        which='both',
        direction='out',
        width=axis_line_width,
        length=tick_length,
        labelsize=tick_label_size,
        bottom=True,
        left=True,
        top=False,
        right=False
    )

    y_text = ax.get_ylim()[0] - 0.12 * (ax.get_ylim()[1] - ax.get_ylim()[0])
    for i in range(3):
        ax.text(
            x_base[i],
            y_text,
            cond_short[i],
            ha='center',
            va='top',
            fontsize=cond_text_size,
            color=[0.2, 0.2, 0.2],
            clip_on=False
        )

plt.tight_layout(h_pad=1.2)
fig.savefig(os.path.join(result_dir, 'ez_ddm_subgroup_patterns_e2.png'), dpi=600, bbox_inches='tight', facecolor='white')
fig.savefig(os.path.join(result_dir, 'ez_ddm_subgroup_patterns_e2.pdf'), bbox_inches='tight', facecolor='white')
plt.show()