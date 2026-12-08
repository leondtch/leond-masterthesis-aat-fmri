"""Figure 3: Group x Time interaction in the three face > baseline models.

Row A: thresholded interaction F-map of each model (axial slice through the main peak).
Row B: pre-post values in the main interaction cluster per group (mean +/- SE, thin lines =
       individual participants).
Runs LOCALLY on the Mac (the CSV has one value per person; nothing individual leaves the Mac).

Usage (Terminal):
  python3 plot_fig3.py <N108_cluster_values.csv> <maps folder> [template.nii]
  maps folder : results/maps/N108 (needs N108_0X_con03_Interaction_..._clusterFWE.nii, X = 1-3)
  template    : default mni_icbm152_2009a_brain_1mm.nii.gz next to this script (skull-stripped
                MNI ICBM152 2009a nonlinear symmetric T1, as bundled with nilearn)
Output (same folder as the CSV):
  fig3_interaction.png        -> figure for Overleaf (6.27 in wide = A4 text width)
  fig3_prepost_means.csv      -> group means/SE/n only (safe to upload)
Needs: pandas, matplotlib, nibabel   (python3 -m pip install --user nibabel)
"""
import os
import sys

import numpy as np
import pandas as pd

try:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    from matplotlib.lines import Line2D
except ImportError:
    sys.exit('matplotlib missing -> run:  python3 -m pip install --user matplotlib')
try:
    import nibabel as nib
except ImportError:
    sys.exit('nibabel missing -> run:  python3 -m pip install --user nibabel')

PEAK = (38, -46, 42)                       # main interaction peak (all three models)
MODELS = [('01', 'Happy > baseline'), ('02', 'Neutral > baseline'), ('03', 'Angry > baseline')]
GROUPS = ['FASTER', 'SCOTT&EVA', 'TAU']
COLORS = {'FASTER': '#1b6ca8', 'SCOTT&EVA': '#d1495b', 'TAU': '#6c757d'}
XLIM, YLIM = (-70, 70), (-108, 72)         # mm shown in the axial brain slices

# ---- layout in inches (A4 text width with 1-in margins = 6.27 in)
W, H = 6.27, 4.85
LEFT, RIGHT, GAP = 0.62, 0.08, 0.14
COLW = (W - LEFT - RIGHT - 2 * GAP) / 3
ROW_B = (0.61, 1.70)                       # bottom, height
ROW_A = (2.73, 1.85)
BRAIN_W = ROW_A[1] * (XLIM[1] - XLIM[0]) / (YLIM[1] - YLIM[0])

plt.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'Liberation Sans', 'DejaVu Sans'],
    'font.size': 10, 'axes.titlesize': 10, 'axes.labelsize': 10, 'legend.fontsize': 9,
    'xtick.labelsize': 8, 'ytick.labelsize': 8, 'xtick.direction': 'out', 'ytick.direction': 'out',
    'axes.spines.top': False, 'axes.spines.right': False, 'axes.linewidth': 0.8,
    'savefig.dpi': 400, 'savefig.bbox': 'standard', 'pdf.fonttype': 42, 'ps.fonttype': 42,
})


def box(x_in, y_in, w_in, h_in):
    """Axes rectangle in inches -> figure fractions."""
    return [x_in / W, y_in / H, w_in / W, h_in / H]


def axial(img, z):
    """Axial slice at world z (mm) of an axis-aligned image, oriented for imshow(origin='lower'):
    left hemisphere on the left (neurological view). Returns slice, extent, actual z."""
    A = img.affine
    if not np.allclose(A[:3, :3], np.diag(np.diag(A[:3, :3])), atol=1e-3):
        sys.exit(f'{img.get_filename()}: rotated/oblique affine not supported')
    data = np.nan_to_num(np.asanyarray(img.dataobj).astype(float))
    k = int(round((z - A[2, 3]) / A[2, 2]))
    sl = data[:, :, k]
    xs = A[0, 3] + A[0, 0] * np.arange(sl.shape[0])
    ys = A[1, 3] + A[1, 1] * np.arange(sl.shape[1])
    if A[0, 0] < 0:
        sl, xs = sl[::-1, :], xs[::-1]
    if A[1, 1] < 0:
        sl, ys = sl[:, ::-1], ys[::-1]
    dx, dy = abs(A[0, 0]) / 2, abs(A[1, 1]) / 2
    return sl.T, [xs[0] - dx, xs[-1] + dx, ys[0] - dy, ys[-1] + dy], A[2, 3] + A[2, 2] * k


def make_figure(csv_path, maps_dir, template_path):
    # ---- individual cluster values (stay on the Mac)
    d = pd.read_csv(csv_path)
    g = d['group'].astype(str).str.upper()
    d['group'] = g.where(~g.str.startswith('SCOTT'), 'SCOTT&EVA')
    t = d['time'].astype(str).str.upper()
    d['T'] = t.map(lambda s: 'T0' if s in ('PRE', 'T0', '1', 'SES-1', 'SES1')
                   else ('T1' if s in ('POST', 'T1', '2', 'SES-2', 'SES2') else s))
    if not set(d['T'].unique()) <= {'T0', 'T1'}:
        sys.exit(f'unknown time labels: {d["T"].unique()} -> adjust the mapping in the script')
    d = d[d['contrast'].astype(str).str.contains('Interaction', case=False)]
    rois = sorted(d['roi'].astype(str).unique())
    roi = next((r for r in rois if 'cluster' in r.lower()), rois[0])
    d = d[d['roi'].astype(str) == roi]
    print('using roi:', roi)

    # ---- maps and template
    tpl = nib.load(os.path.expanduser(template_path))
    imgs = {}
    for code, _ in MODELS:
        hits = sorted(f for f in os.listdir(maps_dir)
                      if f'_{code}_con03_Interaction' in f and f.endswith('clusterFWE.nii'))
        if len(hits) != 1:
            sys.exit(f'model {code}: expected 1 interaction map in {maps_dir}, found {hits}')
        imgs[code] = nib.load(os.path.join(maps_dir, hits[0]))
    fvals = np.concatenate([np.nan_to_num(np.asanyarray(i.dataobj)).ravel() for i in imgs.values()])
    fvals = fvals[fvals > 0]
    fmin, fmax = fvals.min(), fvals.max()
    print(f'F range across the three thresholded maps: {fmin:.2f} - {fmax:.2f}')

    cmap = ListedColormap(plt.get_cmap('inferno')(np.linspace(0.35, 0.95, 256)))
    fig = plt.figure(figsize=(W, H))
    col_x = [LEFT + i * (COLW + GAP) for i in range(3)]

    # ---- row A: brain slices
    t_sl, t_ext, z_t = axial(tpl, PEAK[2])
    t_sl = np.where(t_sl > 0.1 * np.percentile(t_sl[t_sl > 0], 99), t_sl, np.nan)
    vmax_t = np.nanpercentile(t_sl, 99.5)
    for i, (code, title) in enumerate(MODELS):
        ax = fig.add_axes(box(col_x[i], ROW_A[0], BRAIN_W, ROW_A[1]))
        f_sl, f_ext, z_f = axial(imgs[code], PEAK[2])
        ax.imshow(t_sl, extent=t_ext, origin='lower', cmap='gray', vmin=0, vmax=vmax_t,
                  interpolation='bilinear')
        im = ax.imshow(np.where(f_sl > 0, f_sl, np.nan), extent=f_ext, origin='lower', cmap=cmap,
                       vmin=fmin, vmax=fmax, interpolation='nearest')
        ax.set_xlim(*XLIM); ax.set_ylim(*YLIM); ax.set_axis_off()
        fig.text(col_x[i] / W, (ROW_A[0] + ROW_A[1] + 0.08) / H, title, ha='left', va='bottom',
                 fontsize=10)
        peak_val = np.nan_to_num(np.asanyarray(imgs[code].dataobj)).max()
        print(f'{title}: slice z = {z_f:.0f} mm (template z = {z_t:.0f}); max F in map = {peak_val:.2f}')
        if i == 0:
            ax.text(0.0, 1.0, f'z = {int(round(z_f))}', transform=ax.transAxes, ha='left', va='top',
                    fontsize=9, color='0.25')
            ax.text(0.02, 0.0, 'L', transform=ax.transAxes, ha='left', va='bottom', fontsize=9, color='0.25')
            ax.text(0.98, 0.0, 'R', transform=ax.transAxes, ha='right', va='bottom', fontsize=9, color='0.25')
    cax = fig.add_axes(box(col_x[2] + BRAIN_W + 0.06, ROW_A[0] + 0.35, 0.07, ROW_A[1] - 0.80))
    cb = fig.colorbar(im, cax=cax, ticks=[8, 12, 16])
    cb.outline.set_linewidth(0.5)
    cax.tick_params(labelsize=8, length=2)
    cax.set_title('F', fontsize=9, pad=4)

    # ---- row B: pre-post values in the main cluster
    rows, axes = [], []
    for i, (code, title) in enumerate(MODELS):
        ax = fig.add_axes(box(col_x[i], ROW_B[0], COLW, ROW_B[1]), sharey=axes[0] if axes else None)
        axes.append(ax)
        dm = d[d['model'].astype(str).str.startswith(code)].copy()
        dm['dist'] = ((dm.peak_x - PEAK[0])**2 + (dm.peak_y - PEAK[1])**2 + (dm.peak_z - PEAK[2])**2)
        cl = dm.loc[dm['dist'].idxmin(), 'cluster']
        dm = dm[dm['cluster'] == cl]
        pk = dm.iloc[0][['peak_x', 'peak_y', 'peak_z']].astype(int).tolist()
        k = int(dm['k'].iloc[0])
        print(f'{title}: cluster peak {pk}, k = {k}')
        for j, grp in enumerate(GROUPS):
            wide = dm[dm['group'] == grp].pivot_table(index='sub', columns='T', values='value')
            off = (j - 1) * 0.06
            for _, r in wide.iterrows():                       # individual trajectories
                ax.plot([0 + off, 1 + off], [r['T0'], r['T1']], color=COLORS[grp], alpha=0.15, lw=0.5,
                        zorder=1)
            m, se, n = wide.mean(), wide.sem(), len(wide)
            ax.errorbar([0 + off, 1 + off], [m['T0'], m['T1']], yerr=[se['T0'], se['T1']],
                        color=COLORS[grp], lw=1.8, marker='o', ms=4, capsize=2.5, capthick=1, zorder=3)
            rows += [{'model': title, 'peak': pk, 'cluster_k': k, 'group': grp, 'time': tt, 'n': n,
                      'mean': round(m[tt], 3), 'se': round(se[tt], 3)} for tt in ('T0', 'T1')]
        ax.axhline(0, color='0.3', lw=0.6, ls=':', zorder=0)
        ax.set_xticks([0, 1])
        ax.set_xticklabels(['T0', 'T1'])
        ax.set_xlim(-0.3, 1.3)
        if i > 0:
            ax.tick_params(labelleft=False)
    axes[0].set_ylabel('Parameter estimate (a.u.)')
    axes[0].margins(y=0.04)

    ns = {grp: next(r['n'] for r in rows if r['group'] == grp) for grp in GROUPS}
    handles = [Line2D([], [], color=COLORS[g], lw=1.8, marker='o', ms=4) for g in GROUPS]
    fig.legend(handles, [f'{g} (n = {ns[g]})' for g in GROUPS], loc='center', ncol=3, frameon=False,
               bbox_to_anchor=((LEFT + (W - LEFT - RIGHT) / 2) / W, 0.19 / H), handlelength=1.8,
               columnspacing=1.6)

    fig.text(0.04 / W, (ROW_A[0] + ROW_A[1] + 0.08) / H, 'A', fontsize=11, fontweight='bold',
             ha='left', va='bottom')
    fig.text(0.04 / W, (ROW_B[0] + ROW_B[1] + 0.14) / H, 'B', fontsize=11, fontweight='bold',
             ha='left', va='bottom')
    return fig, rows


if __name__ == '__main__':
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    src = os.path.expanduser(sys.argv[1])
    maps_dir = os.path.expanduser(sys.argv[2])
    template = sys.argv[3] if len(sys.argv) > 3 else os.path.join(
        os.path.dirname(os.path.abspath(__file__)), 'mni_icbm152_2009a_brain_1mm.nii.gz')
    if not os.path.exists(os.path.expanduser(template)):
        sys.exit(f'template not found: {template} -> put mni_icbm152_2009a_brain_1mm.nii.gz next to this script')
    fig, rows = make_figure(src, maps_dir, template)
    out = os.path.dirname(src)
    # Methods:
    # 1. Row A: thresholded Group x Time F-maps (p < .001 voxel level, k >= 50, cluster-level FWE < .05)
    #    of the three face > baseline models, axial slice through the main peak, on the skull-stripped
    #    MNI ICBM152 2009a template (display only; the analysis space was MNI152NLin6Asym).
    # 2. Row B: per participant, the mean parameter estimate across all voxels of the main interaction
    #    cluster (peak [38 -46 42]) at T0 and T1, extracted separately for each model.
    # 3. Thick lines: group mean +/- SE; thin lines: individual participants.
    # 4. Cluster values are selected by the interaction test itself -> illustration only, no inference.
    fig.savefig(os.path.join(out, 'fig3_interaction.png'))
    plt.close(fig)
    pd.DataFrame(rows).to_csv(os.path.join(out, 'fig3_prepost_means.csv'), index=False)
    print('written: fig3_interaction.png and fig3_prepost_means.csv in', out)
