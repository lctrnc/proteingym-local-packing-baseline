import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = '/working_dir/c_0d2dcf4f4d376125/artifacts/file_generation/ttl=63d/intermediate'
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    'font.family': 'serif',
    'font.size': 9.5,
    'axes.titlesize': 10.5,
    'axes.titleweight': 'bold',
    'axes.labelsize': 9.5,
    'xtick.labelsize': 8.5,
    'ytick.labelsize': 8.5,
    'legend.fontsize': 8.0,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'axes.grid': True,
    'grid.alpha': 0.25,
    'grid.linestyle': '--',
})

MAINBLUE = '#284B6E'
DARKGREEN = '#37694B'
AMBER = '#C87D20'
CRIMSON = '#A83232'
SLATE = '#5C6F82'
PURPLE = '#6B4C8A'

# =====================================================================
# FIGURE 1: Physical Scale (Radius R) & Offset (c) Laws (217/217 assays)
# =====================================================================
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.1), dpi=300)

# Panel A: Radius R sweep (BurB62_c4)
r_labels = ['6', '8', '10', '12', '14', '16', '20', r'$\infty$']
x_r = np.arange(len(r_labels))
off_pg_r = [0.3590, 0.3936, 0.4016, 0.4047, 0.4037, 0.4012, 0.3961, 0.3809]
raw_r    = [0.3753, 0.4077, 0.4173, 0.4203, 0.4199, 0.4181, 0.4135, 0.4003]
stab_r   = [0.468,  0.488,  0.495,  0.492,  0.487,  0.480,  0.470,  0.462]
bind_r   = [0.300,  0.339,  0.343,  0.344,  0.339,  0.332,  0.323,  0.300]
act_r    = [0.349,  0.382,  0.396,  0.404,  0.408,  0.409,  0.409,  0.394]

ax1.axvspan(2, 5, color='#E6EEF6', alpha=0.65, label='Optimal plateau (10–16 Å)')
ax1.plot(x_r, off_pg_r, '-o', color=MAINBLUE, lw=2.2, ms=6, label='Official PG (5-cat macro)')
ax1.plot(x_r, stab_r, '--s', color=DARKGREEN, lw=1.5, ms=4.5, label='Stability (peak 10 Å: 0.495)')
ax1.plot(x_r, act_r, '--^', color=AMBER, lw=1.5, ms=4.5, label='Activity (peak 14–16 Å: 0.409)')
ax1.plot(x_r, bind_r, ':d', color=CRIMSON, lw=1.6, ms=4.5, label='Binding (peak 12 Å: 0.344)')

ax1.annotate('Peak: 12 Å\n(0.4047)', xy=(3, 0.4047), xytext=(3.6, 0.365),
             arrowprops=dict(arrowstyle='->', color=MAINBLUE, lw=1.1),
             fontsize=8.2, fontweight='bold', color=MAINBLUE)
ax1.set_xticks(x_r)
ax1.set_xticklabels(r_labels)
ax1.set_xlabel(r'Contact Cutoff Radius $R$ ($\mathrm{\AA}$)')
ax1.set_ylabel(r'Spearman $\rho$ (217/217 assays, 2.47M variants)')
ax1.set_title('A. Locality Law: Contact Shell Radius Sensitivity')
ax1.set_ylim(0.285, 0.515)
ax1.legend(loc='lower left', frameon=True, facecolor='white', framealpha=0.9)

# Panel B: Offset c sweep at R = 12 A
c_labels = ['0', '2', '4', '5', '6', '7', '8', '10', '15', '25', '100']
x_c = np.arange(len(c_labels))
off_pg_c = [0.3032, 0.3795, 0.4047, 0.4085, 0.4100, 0.4099, 0.4087, 0.4057, 0.3967, 0.3845, 0.3606]
raw_c    = [0.3002, 0.3905, 0.4203, 0.4251, 0.4270, 0.4272, 0.4264, 0.4236, 0.4155, 0.4044, 0.3844]

ax2.axvspan(3, 6, color='#E6EEF6', alpha=0.65, label=r'Plateau $c \in [5, 8]$')
ax2.plot(x_c, raw_c, '--s', color=SLATE, lw=1.6, ms=4.5, label='Raw assay mean (217 assays)')
ax2.plot(x_c, off_pg_c, '-o', color=MAINBLUE, lw=2.3, ms=6, label='Official PG (186 UniProts)')
ax2.axhline(0.4018, color=DARKGREEN, ls='-.', lw=1.4, label='Additive LOUO (0.4018)')
ax2.axhline(0.3481, color=CRIMSON, ls=':', lw=1.5, label=r'$\mathrm{WCN}_{C\beta}$ only limit (0.3481)')

ax2.annotate('Interior LOUO peak\nc = 6 (186/186 folds)\nPG = 0.4100',
             xy=(4, 0.4100), xytext=(1.3, 0.335),
             arrowprops=dict(arrowstyle='->', color=MAINBLUE, lw=1.1),
             fontsize=8.0, fontweight='bold', color=MAINBLUE)
ax2.set_xticks(x_c)
ax2.set_xticklabels(c_labels)
ax2.set_xlabel(r'BLOSUM62 Shift Offset $c$ in $\mathrm{WCN}_{C\beta}(i)\cdot(\mathrm{B62}-c)$')
ax2.set_ylabel(r'Spearman $\rho$')
ax2.set_title(r'B. Offset $c$ Optimum & Asymptotic Decay ($R = 12\,\mathrm{\AA}$)')
ax2.set_ylim(0.290, 0.440)
ax2.legend(loc='lower right', frameon=True, facecolor='white', framealpha=0.9)

plt.tight_layout(w_pad=2.0)
plt.savefig(os.path.join(OUT, 'fig1_physical_scale_curves.pdf'), bbox_inches='tight')
plt.close()

# =====================================================================
# FIGURE 2: Spectral vs Local Structural Ablation & Mutational Depth
# =====================================================================
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.1), dpi=300)

# Panel A: Structural descriptor progression (singles vs full)
models_a = [
    'Fiedler Hinge\n(Global, 8Å)',
    'BLOSUM62\n(Seq only)',
    'pLDDT\n(AF2 conf.)',
    r'MP Diag $L^+_{ii}$' + '\n(Binary 8Å)',
    'Degree 8Å\n(Binary)',
    r'MP Stiff $1/L^+_{ii}$' + '\n(1/d², 12Å)',
    r'$\mathrm{WCN}_{C\alpha}$ 12Å' + '\n(Local)',
    r'$\mathrm{WCN}_{C\beta}$ 12Å' + '\n(Side-chain)',
    'Additive LOUO\n(WCN + B62)',
    'BurB62 (c=4)\n(Fixed)',
    'BurB62 LOUO\n(c=6, OOS)',
]
vals_a = [0.0834, 0.2190, 0.2129, 0.2771, 0.2832, 0.3004, 0.3166, 0.3537, 0.4018, 0.4047, 0.4100]
colors_a = [CRIMSON, SLATE, SLATE, CRIMSON, SLATE, CRIMSON, AMBER, AMBER, DARKGREEN, MAINBLUE, MAINBLUE]

y_pos = np.arange(len(models_a))
bars = ax1.barh(y_pos, vals_a, color=colors_a, height=0.68, edgecolor='none', alpha=0.90)
for b, v in zip(bars, vals_a):
    ax1.text(v + 0.006, b.get_y() + b.get_height()/2, f'{v:.3f}', va='center', fontsize=7.8, fontweight='bold')
ax1.set_yticks(y_pos)
ax1.set_yticklabels(models_a, fontsize=7.6)
ax1.set_xlim(0, 0.475)
ax1.set_xlabel(r'Spearman $\rho$')
ax1.set_title('A. Global Spectral vs. Local Packing Progression')
# Legend patches
from matplotlib.patches import Patch
ax1.legend(handles=[
    Patch(color=CRIMSON, label='Global spectral'),
    Patch(color=AMBER, label='Local WCN'),
    Patch(color=MAINBLUE, label='Multiplicative BurB62'),
], loc='lower right', fontsize=7.4, frameon=True, facecolor='white')

# Panel B: Mutational Depth Stratification (Official_PG)
depths = ['Single\n(d=1, n=217)', 'Double\n(d=2, n=69)', 'High-order\n(d≥3, n=11)', 'All Multi\n(d≥2, n=69)']
x_d = np.arange(len(depths))
w_bar = 0.24
bur_d = [0.3985, 0.2865, 0.3909, 0.3378]
add_d = [0.3813, 0.2636, 0.3573, 0.3170]
wcn_d = [0.3345, 0.2488, 0.3431, 0.3027]

b1 = ax2.bar(x_d - w_bar, wcn_d, width=w_bar, color=AMBER, label=r'$\mathrm{WCN}_{C\beta}$ only')
b2 = ax2.bar(x_d,         add_d, width=w_bar, color=DARKGREEN, label='Additive (WCN + B62)')
b3 = ax2.bar(x_d + w_bar, bur_d, width=w_bar, color=MAINBLUE, label='BurB62 (c=4)')

for bars_grp in (b1, b2, b3):
    for b in bars_grp:
        h = b.get_height()
        ax2.text(b.get_x() + b.get_width()/2, h + 0.007, f'{h:.3f}', ha='center', va='bottom', fontsize=7.0)

# Mark -Depth baseline on d>=3 and multi
ax2.scatter([2, 3], [0.303, 0.313], color=CRIMSON, marker='D', s=42, zorder=5, label=r'$-{\rm Depth}$ baseline (n=11)')

ax2.set_xticks(x_d)
ax2.set_xticklabels(depths, fontsize=8.0)
ax2.set_ylim(0.18, 0.455)
ax2.set_ylabel(r'Official PG Spearman $\rho$')
ax2.set_title('B. Stratification by Mutational Depth')
ax2.legend(loc='upper right', fontsize=7.4, frameon=True, facecolor='white')

plt.tight_layout(w_pad=2.0)
plt.savefig(os.path.join(OUT, 'fig2_spectral_vs_local_ablation.pdf'), bbox_inches='tight')
plt.close()

# =====================================================================
# FIGURE 3: UniProt-Clustered Bootstrap 95% CI Forest Plot (n=186)
# =====================================================================
fig, ax = plt.subplots(figsize=(8.6, 4.4), dpi=300)

comp_names = [
    'BLOSUM62 (seq only)',
    'ProteinMPNN (2M, struct)',
    r'$\mathrm{WCN}_{C\beta}$ only (12Å)',
    'MIF (3M, struct GNN)',
    'Additive (WCN + B62)',
    'EVmutation (Potts, MSA)',
    'ESM-1b (650M, PLM)',
    'MIF-ST (643M, seq+struct)',
    'ESM-IF1 (142M, inv. fold)',
    'GEMME (MSA epistatic)',
]
# Point estimate in Official_PG (Bur_c4=0.4047 minus model Official_PG) and exact Boot95%_PG from Cell 7
pt_pg = [
    0.4047 - 0.2190,   # +0.1857
    0.4047 - 0.2573,   # +0.1474
    0.4047 - 0.3481,   # +0.0566
    0.4047 - 0.3831,   # +0.0216
    0.4047 - 0.3919,   # +0.0128
    0.4047 - 0.3953,   # +0.0094
    0.4047 - 0.3941,   # +0.0106
    0.4047 - 0.3999,   # +0.0048
    0.4047 - 0.4224,   # -0.0177
    0.4047 - 0.4547,   # -0.0500
]
ci_lo = [+0.1690, +0.1232, +0.0434, +0.0030, +0.0097, -0.0153, -0.0211, -0.0160, -0.0436, -0.0725]
ci_hi = [+0.2040, +0.1736, +0.0693, +0.0416, +0.0162, +0.0370, +0.0477, +0.0256, +0.0121, -0.0246]
p_lbls = [
    r'$p_{\mathrm{Uni}} = 5.6\times 10^{-31}$',
    r'$p_{\mathrm{Uni}} = 9.3\times 10^{-13}$',
    r'$p_{\mathrm{Uni}} = 4.8\times 10^{-11}$',
    r'$p_{\mathrm{Uni}} = 1.3\times 10^{-3}$',
    r'$p_{\mathrm{Uni}} = 1.9\times 10^{-15}$',
    r'$p_{\mathrm{Uni}} = 0.509$ (n.s.)',
    r'$p_{\mathrm{Uni}} = 0.351$ (n.s.)',
    r'$p_{\mathrm{Uni}} = 0.755$ (n.s.)',
    r'$p_{\mathrm{Uni}} = 4.8\times 10^{-4}$',
    r'$p_{\mathrm{Uni}} = 2.9\times 10^{-12}$',
]

y_f = np.arange(len(comp_names))[::-1]
ax.axvline(0.0, color='black', ls='--', lw=1.2, alpha=0.8)

for yi, pt, lo, hi, pl in zip(y_f, pt_pg, ci_lo, ci_hi, p_lbls):
    if lo > 0:
        col = MAINBLUE
    elif hi < 0:
        col = CRIMSON
    else:
        col = SLATE
    ax.plot([lo, hi], [yi, yi], color=col, lw=2.3)
    ax.plot([lo, lo], [yi - 0.14, yi + 0.14], color=col, lw=1.6)
    ax.plot([hi, hi], [yi - 0.14, yi + 0.14], color=col, lw=1.6)
    ax.scatter([pt], [yi], color=col, s=46, zorder=4)
    ax.text(0.215, yi, pl, va='center', ha='left', fontsize=8.0, color=col)

ax.set_yticks(y_f)
ax.set_yticklabels(comp_names, fontsize=8.6)
ax.set_xlim(-0.085, 0.325)
ax.set_xlabel(r'Official ProteinGym $\Delta\rho = \rho(\mathrm{BurB62}_{c=4}) - \rho(\mathrm{Comparator})$ with 95% UniProt-Cluster Bootstrap CI ($n=186$)')
ax.set_title(r'Paired UniProt-Clustered Comparison Against Baselines & Official ProteinGym v1.3 Models', pad=12)
ax.set_ylim(-0.6, 10.35)
ax.text(-0.080, 9.85, r'$\leftarrow$ Comparator better', fontsize=7.8, color=CRIMSON, fontweight='bold')
ax.text(0.015, 9.85, r'BurB62 better $\rightarrow$', fontsize=7.8, color=MAINBLUE, fontweight='bold')

plt.tight_layout()
plt.savefig(os.path.join(OUT, 'fig3_leaderboard_uniprot_forest.pdf'), bbox_inches='tight')
plt.close()
print("Generated all 3 vector PDF figures cleanly.")
