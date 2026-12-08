"""Exploratory check: does verbal IQ (MWT-B) moderate the group differences in pre-post change
in the main Group x Time cluster (peak [38 -46 42])? Runs LOCALLY on the Mac (individual data).

Usage (Terminal):
  python3 iq_check.py <N108_cluster_values.csv> <FS_Questionnaire_final_scores2025-10-23.csv>
Output (next to the cluster-values file):
  iq_check_results.csv   -> aggregated statistics only (safe to upload)
Models per contrast (change = T1 - T0 in the cluster; IQ mean-centered):
  M0: change ~ group                M1: change ~ group + IQ          M2: change ~ group * IQ
  Tests: IQ x group (M2 vs M1), IQ (M1 vs M0), group adjusted for IQ (M1 vs IQ only)
Note: the cluster was selected for a Group x Time effect, so the group effect is inflated (circular);
only the IQ terms are informative, and all results are exploratory.
"""
import os
import sys

import numpy as np
import pandas as pd
try:
    from scipy import stats
except ImportError:
    sys.exit('scipy missing -> run:  python3 -m pip install --user scipy')

PEAK = (38, -46, 42)
MODELS = [('01', 'Happy > baseline'), ('02', 'Neutral > baseline'), ('03', 'Angry > baseline')]

cv_path, fs_path = (os.path.expanduser(a) for a in sys.argv[1:3])
cv = pd.read_csv(cv_path)
fs = pd.read_csv(fs_path, na_values=['NA', ''], encoding='utf-8-sig', dtype=str)
fs = fs[fs['session'] == 'PRE'].copy()
fs['bids'] = fs['id'].str.replace('-', '', regex=False)
iq = dict(zip(fs['bids'], pd.to_numeric(fs['MWT_B_IQ'], errors='coerce')))

g = cv['group'].astype(str).str.upper()
cv['group'] = g.where(~g.str.startswith('SCOTT'), 'SCOTT&EVA')
t = cv['time'].astype(str).str.upper()
cv['T'] = t.map(lambda s: 'T0' if s in ('PRE', 'T0', '1', 'SES-1', 'SES1') else ('T1' if s in ('POST', 'T1', '2', 'SES-2', 'SES2') else s))
cv = cv[cv['contrast'].astype(str).str.contains('Interaction', case=False)]
rois = sorted(cv['roi'].astype(str).unique())
cv = cv[cv['roi'].astype(str) == next((r for r in rois if 'cluster' in r.lower()), rois[0])]


def ols_rss(y, X):
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ b
    return float(r @ r), X.shape[1]


def ftest(y, X_full, X_red):
    rss_f, p_f = ols_rss(y, X_full)
    rss_r, p_r = ols_rss(y, X_red)
    df1, df2 = p_f - p_r, len(y) - p_f
    F = ((rss_r - rss_f) / df1) / (rss_f / df2)
    return F, df1, df2, stats.f.sf(F, df1, df2)


rows = []
for code, name in MODELS:
    dm = cv[cv['model'].astype(str).str.startswith(code)].copy()
    dist = (dm.peak_x - PEAK[0])**2 + (dm.peak_y - PEAK[1])**2 + (dm.peak_z - PEAK[2])**2
    dm = dm[dm['cluster'] == dm.loc[dist.idxmin(), 'cluster']]
    w = dm.pivot_table(index=['sub', 'group'], columns='T', values='value').reset_index()
    w['change'] = w['T1'] - w['T0']
    w['bids'] = w['sub'].astype(str).str.replace('sub-', '', regex=False)
    w['iq'] = w['bids'].map(iq)
    miss = w[w['iq'].isna()].groupby('group').size().to_dict()
    print(f'{name}: {len(w)} participants, missing IQ per group: {miss or "none"}')
    w = w.dropna(subset=['change', 'iq'])
    y = w['change'].to_numpy()
    iqc = (w['iq'] - w['iq'].mean()).to_numpy()
    G = pd.get_dummies(w['group'])[['SCOTT&EVA', 'TAU']].to_numpy(float)   # reference = FASTER
    one = np.ones((len(y), 1))
    X0 = np.hstack([one, G])
    X1 = np.hstack([one, G, iqc[:, None]])
    X2 = np.hstack([one, G, iqc[:, None], G * iqc[:, None]])
    Xiq = np.hstack([one, iqc[:, None]])
    for test, (Xf, Xr) in {'IQ x Group (moderation)': (X2, X1), 'IQ (main effect)': (X1, X0),
                           'Group adjusted for IQ': (X1, Xiq)}.items():
        F, d1, d2, p = ftest(y, Xf, Xr)
        rows.append({'contrast': name, 'test': test, 'n': len(y), 'F': round(F, 2), 'df1': d1, 'df2': d2,
                     'p': round(p, 3)})
    for grp in ['FASTER', 'SCOTT&EVA', 'TAU']:
        s = w[w['group'] == grp]
        r, p = stats.pearsonr(s['iq'], s['change']) if len(s) > 3 else (np.nan, np.nan)
        rows.append({'contrast': name, 'test': f'r(IQ, change) in {grp}', 'n': len(s), 'F': np.nan,
                     'df1': np.nan, 'df2': np.nan, 'p': round(p, 3), 'r': round(r, 2)})

out = pd.DataFrame(rows)
path = os.path.join(os.path.dirname(cv_path), 'iq_check_results.csv')
out.to_csv(path, index=False)
print(out.to_string(index=False))
print('\nwritten:', path)
