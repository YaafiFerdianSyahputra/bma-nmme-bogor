import json, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import norm
from scipy.optimize import brentq

OUT = 'figures/'
import os; os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({'font.family': 'Liberation Sans', 'font.size': 9, 'axes.spines.top': False,
                     'axes.spines.right': False, 'savefig.dpi': 600})

d = pd.read_excel('data/20230630-DataCurahHujan.xlsx', 'Citeko').rename(columns={'NCEP-CSFv2': 'NCEP-CFSv2'})
d['m'] = pd.to_datetime(d.Date).dt.month
M = ['NCEP-CFSv2', 'COLA-RSMAS-CCSM4', 'NASA-GEOSS2S', 'CanSIPS-IC3', 'GFDL-SPEAR']
F = d[M].values; y = d.Y.values
COL = {'NCEP-CFSv2': '#0072B2', 'COLA-RSMAS-CCSM4': '#E69F00', 'NASA-GEOSS2S': '#009E73',
       'CanSIPS-IC3': '#D55E00', 'GFDL-SPEAR': '#CC79A7'}
MK = {'NCEP-CFSv2': 'o', 'COLA-RSMAS-CCSM4': 's', 'NASA-GEOSS2S': '^', 'CanSIPS-IC3': 'D', 'GFDL-SPEAR': 'v'}

# Fig 2: Taylor diagram
sd_o = d.Y.std()
fig = plt.figure(figsize=(3.6, 4.0))
ax = fig.add_subplot(111, projection='polar')
ax.set_thetamin(0); ax.set_thetamax(90); rmax = 1.9; ax.set_rlim(0, rmax)
rt = [0, .2, .4, .6, .8, .9, .95, .99, 1]
ax.set_thetagrids(np.degrees(np.arccos(rt)), [str(v) for v in rt])
ax.set_rgrids([0.5, 1.0, 1.5], ['0.5', '1.0', '1.5'])
th = np.linspace(0, np.pi / 2, 200); rr = np.linspace(0, rmax, 200); TH, RR = np.meshgrid(th, rr)
cs = ax.contour(TH, RR, np.sqrt(1 + RR ** 2 - 2 * RR * np.cos(TH)), levels=[0.5, 1.0, 1.5], colors='0.6',
                linestyles='--', linewidths=0.7)
ax.clabel(cs, fmt='%.1f', fontsize=7)
ax.plot(0, 1, 'k*', ms=12, label='Observed', clip_on=False)
for m in M:
    r = np.corrcoef(d[m], y)[0, 1]; s = d[m].std() / sd_o
    ax.plot(np.arccos(r), s, MK[m], color=COL[m], ms=7, label=m)
ax.text(np.radians(42), rmax * 1.18, 'Correlation', ha='center', rotation=-48, fontsize=8)
ax.set_xlabel('Normalized standard deviation', labelpad=14)
ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.16), ncol=2, fontsize=7, frameon=False)
fig.subplots_adjust(left=0.1, right=0.88, top=0.9, bottom=0.27)
fig.savefig(OUT + 'Fig2.png'); plt.close(fig)

# Fig 3: monthly RMSE heatmap
R = d.groupby('m').apply(lambda t: pd.Series({m: np.sqrt(((t[m] - t.Y) ** 2).mean()) for m in M}))
months = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec']
fig, ax = plt.subplots(figsize=(3.6, 3.6))
im = ax.imshow(R.values, cmap='viridis', aspect='auto')
for i in range(12):
    for j in range(5):
        v = R.values[i, j]
        ax.text(j, i, f'{v:.0f}', ha='center', va='center', fontsize=7, color='white' if v < 300 else 'black')
ax.set_xticks(range(5), M, rotation=35, ha='right', fontsize=7.5); ax.set_yticks(range(12), months)
for sp in ax.spines.values(): sp.set_visible(False)
cb = fig.colorbar(im, ax=ax, fraction=0.05); cb.set_label('RMSE (mm)')
fig.tight_layout(); fig.savefig(OUT + 'Fig3.png'); plt.close(fig)

# Fig 4: (a) spread-error, (b) VRH
rng = F.max(1) - F.min(1); ae = np.abs(F.mean(1) - y)
b, a = np.polyfit(rng, ae, 1); r = np.corrcoef(rng, ae)[0, 1]
rank = (F < y[:, None]).sum(1) + 1; freq = np.bincount(rank, minlength=7)[1:] / len(y)
fig, axs = plt.subplots(1, 2, figsize=(6.8, 2.6))
axs[0].scatter(rng, ae, s=6, color='#1b2a8a', alpha=0.7, lw=0)
xx = np.linspace(0, rng.max(), 2); axs[0].plot(xx, a + b * xx, 'r', lw=1.5, label=f'Linear fit (r = {r:.3f})')
axs[0].set_xlabel('Ensemble range (mm)'); axs[0].set_ylabel('Absolute error (mm)')
axs[0].legend(frameon=False, fontsize=7, loc='upper right'); axs[0].grid(alpha=0.3)
axs[1].bar(range(1, 7), freq, color='0.75', edgecolor='k', width=1.0)
axs[1].axhline(1 / 6, color='k', ls='--', lw=1, label='Uniform (1/6)')
for i, v in enumerate(freq): axs[1].text(i + 1, v + 0.004, f'{v:.3f}', ha='center', fontsize=7)
axs[1].set_xticks(range(1, 7)); axs[1].set_xlabel('Rank of observation'); axs[1].set_ylabel('Relative frequency')
axs[1].set_ylim(0, 0.25); axs[1].legend(frameon=False, fontsize=7, loc='upper left')
for ax, lab in zip(axs, ['(a)', '(b)']):
    ax.text(-0.2, 1.04, lab, transform=ax.transAxes, fontsize=10, fontweight='bold')
fig.tight_layout(); fig.savefig(OUT + 'Fig4.png'); plt.close(fig)

# Fig 5: BMA predictive PDFs, June 2023
nb = json.load(open('BMA_Raftery_Citeko.ipynb'))
code = [''.join(c['source']) for c in nb['cells'] if c['cell_type'] == 'code']
gl = {'np': np, 'pd': pd, 'norm': norm, 'brentq': brentq, 'EM_TOL': np.sqrt(np.finfo(float).eps), 'EM_MAXITER': 100000}
for c in code:
    if c.lstrip().startswith('def '):
        try: exec(c, gl)
        except NameError: pass
t = len(d) - 1; f = F[t]; yo = y[t]; LAG = 1
fig, axs = plt.subplots(3, 1, figsize=(6.8, 7.6))
summary = {}
for ax, N, lab in zip(axs, [12, 24, 36], ['(a)', '(b)', '(c)']):
    fit = gl['fit_bma'](F[t - LAG - N:t - LAG], y[t - LAG - N:t - LAG])
    mu_k = gl['bma_components'](fit, f); s_ = fit['sigma']
    q = lambda p: gl['bma_quantile'](p, fit, f)
    med, p10, p90 = q(.5), q(.1), q(.9)
    xs = np.linspace(-250, 650, 1200)
    for k, m in enumerate(M):
        ax.plot(xs, fit['w'][k] * norm.pdf(xs, mu_k[k], s_), color=COL[m], lw=1, label=f'{m} (w = {fit["w"][k]:.3f})')
    ax.plot(xs, gl['bma_pdf'](xs, fit, f), 'k', lw=2, label='BMA predictive PDF')
    ax.axvline(med, color='k', lw=0.9, label=f'Median ({med:.1f} mm)')
    ax.axvline(p10, color='k', ls='--', lw=0.9, label=f'10th/90th percentiles ({p10:.1f}, {p90:.1f} mm)')
    ax.axvline(p90, color='k', ls='--', lw=0.9)
    ax.axvline(yo, color='orange', lw=2, label=f'Observed ({yo:.2f} mm)')
    ax.plot(yo, gl['bma_pdf'](yo, fit, f), 'o', color='orange', mec='k', ms=6, zorder=5)
    ax.plot(f, np.zeros_like(f), 'v', color='0.35', ms=6, clip_on=False, zorder=5, label='Raw ensemble')
    ax.set_xlim(xs.min(), xs.max()); ax.set_ylim(bottom=0); ax.set_ylabel('Probability density')
    ax.text(-0.09, 1.02, lab, transform=ax.transAxes, fontsize=10, fontweight='bold')
    ax.legend(fontsize=6.5, loc='upper left', bbox_to_anchor=(1.01, 1.0), frameon=False)
    summary[N] = dict(sigma=s_, med=med, p10=p10, p90=p90, crps=gl['crps_bma'](yo, fit, f),
                      pit=float(gl['bma_cdf'](yo, fit, f)), w=fit['w'].round(5).tolist())
axs[-1].set_xlabel('Monthly rainfall (mm)')
fig.tight_layout(); fig.savefig(OUT + 'Fig5.png'); plt.close(fig)
print(json.dumps(summary, indent=1))
