#!/usr/bin/env python3
"""
baseline_stats.py  -  Baseline (T0) sample characteristics for the AAT fMRI thesis
(final sample N = 108: FASTER 31 / SCOTT&EVA 29 / TAU 48; Leon, Dec 2026)

Runs LOCALLY on your computer, so BlindingORG.xlsx never has to be uploaded.
Only aggregated tables (means, SDs, test statistics) are written.

Usage (Terminal):
    pip3 install pandas scipy numpy openpyxl        # once
    python3 baseline_stats.py  <FS_Questionnaire_final_scores.csv>  <BlindingORG.xlsx>  <output_folder>  [scan_site_per_session.csv]

    The optional 4th file (written by the level-2 run, results folder) replaces the questionnaire's
    test_site by the scanner site at T0 (from the scanner serial number).

Output (in <output_folder>):
    table1_baseline.csv / table1_baseline.tex   -> Results 3.1 (Table 1)
    appB_shapiro.csv / .tex                      -> Appendix B: normality per variable x group
    appB_levene.csv / .tex                       -> Appendix B: homogeneity of variance
    appB_outliers_iqr.csv / .tex                 -> Appendix B: outliers (1.5 x IQR rule)
    appB_chi2_assumptions.csv / .tex             -> Appendix B: expected cell counts (categorical)
    appB_posthoc.csv                             -> Appendix B: pairwise tests after significant omnibus tests
    missing_values.csv                           -> n available per variable and group
    run_log.txt                                  -> group labels found, matched IDs, warnings
"""
import sys, os, re
import numpy as np
import pandas as pd
from scipy import stats

# ------------------------------------------------------------------ settings
# Participant codes are read from the local folder (not part of the repository, see README):
#   local/final_sample_ids.txt   final sample (N = 108), 5-digit codes separated by spaces or new lines
#   local/qc_exclusions.tsv      one line per QC exclusion: <5-digit code><TAB><reason>
LOCAL = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'local')
FINAL_IDS = open(os.path.join(LOCAL, 'final_sample_ids.txt')).read().split()
EXCLUDED_QC = dict(l.split('\t', 1) for l in open(os.path.join(LOCAL, 'qc_exclusions.tsv')).read().strip().splitlines())

CENTRE = {'Berlin': '01', 'Dresden': '02', 'Essen': '03', 'Freiburg': '04', 'Mannheim': '05', 'Tuebingen': '06'}

CONTINUOUS = [  # (column in FS file, label in table)
    ('age',                 'Age (years)'),
    ('years_of_education',  'Years of education'),
    ('MWT_B_IQ',            'Verbal IQ (MWT-B)'),
    ('CFT_20-R',            'Nonverbal IQ (CFT 20-R)'),
    ('AQ_sum_score',        'AQ sum score'),
    ('SRS_sum_score',       'SRS sum score'),
    ('BDI_sum_score',       'BDI-II sum score'),
    ('GAF_Score_Screening', 'GAF (screening)'),
]
CATEGORICAL = [
    ('gender',                              'Gender'),
    ('test_site',                           'Scanning site'),
    ('highest_education_level_4categories', 'Highest education'),
    ('Psychopharmaka',                      'Psychotropic medication'),
    ('psychotherapeutischer_Behandlung',    'Current psychotherapy'),
]
LEVEL_LABELS = {'MAN': 'male', 'WOMAN': 'female', 'YES': 'yes', 'NO': 'no',
                'colleage, universtity or and higher': 'university degree',
                'vocational training': 'vocational training', 'secondary education': 'secondary school'}
ALPHA = .05
N_PERM = 20000          # Monte Carlo permutations for categorical tests with small expected counts
RNG = np.random.default_rng(2026)

# ------------------------------------------------------------------ helpers
def canon_group(label):
    s = str(label).upper()
    if 'FASTER' in s: return 'FASTER'
    if 'SCOTT' in s:  return 'SCOTT&EVA'
    if 'TAU' in s or 'TREATMENT AS USUAL' in s: return 'TAU'
    return None

GROUPS = ['FASTER', 'SCOTT&EVA', 'TAU']

def fmt_p(p):
    if p is None or np.isnan(p): return ''
    return '< .001' if p < .001 else ('> .999' if p > .999 else f'{p:.3f}'.lstrip('0'))

def welch_anova(samples):
    k = len(samples)
    n = np.array([len(x) for x in samples]); m = np.array([np.mean(x) for x in samples])
    v = np.array([np.var(x, ddof=1) for x in samples]); w = n / v
    mw = np.sum(w * m) / np.sum(w)
    a = np.sum(w * (m - mw) ** 2) / (k - 1)
    tmp = np.sum((1 - w / np.sum(w)) ** 2 / (n - 1))
    b = 1 + 2 * (k - 2) / (k ** 2 - 1) * tmp
    F = a / b; df2 = (k ** 2 - 1) / (3 * tmp)
    return F, k - 1, df2, stats.f.sf(F, k - 1, df2)

def perm_chi2(table, n_perm=N_PERM):
    """Monte Carlo p-value for the chi-square statistic (fixed margins)."""
    table = np.asarray(table)
    obs = stats.chi2_contingency(table, correction=False)[0]
    rows = np.repeat(np.arange(table.shape[0]), table.sum(1))
    cols = np.repeat(np.arange(table.shape[1]), table.sum(0))
    count = 0
    for _ in range(n_perm):
        perm = RNG.permutation(cols)
        t = np.zeros_like(table)
        np.add.at(t, (rows, perm), 1)
        with np.errstate(divide='ignore', invalid='ignore'):
            e = np.outer(t.sum(1), t.sum(0)) / t.sum()
            chi = np.nansum((t - e) ** 2 / e)
        count += chi >= obs - 1e-12
    return obs, (count + 1) / (n_perm + 1)

def to_tex(df, path, caption, label):
    cols = 'l' + 'c' * (df.shape[1] - 1)
    lines = ['\\begin{table}[htbp]', '\\centering', f'\\caption{{{caption}}}', f'\\label{{{label}}}',
             '\\small', f'\\begin{{tabular}}{{{cols}}}', '\\toprule',
             ' & '.join(str(c).replace('&', '\\&') for c in df.columns) + ' \\\\', '\\midrule']
    for _, r in df.iterrows():
        cells = []
        for x in r.values:
            x = str(x).replace('&', '\\&').replace('%', '\\%')
            for a, b in [('χ²', '$\\chi^2$'), ('η²', '$\\eta^2$'), ('ε²', '$\\varepsilon^2$'), ('ω²', '$\\omega^2$'), ('< .001', '$<$ .001')]:
                x = x.replace(a, b)
            cells.append(x)
        lines.append(' & '.join(cells) + ' \\\\')
    lines += ['\\bottomrule', '\\end{tabular}', '\\end{table}']
    open(path, 'w').write('\n'.join(lines) + '\n')


PAIRS = [(0, 1), (0, 2), (1, 2)]

def cohens_d(a, b):
    sp = np.sqrt(((len(a) - 1) * np.var(a, ddof=1) + (len(b) - 1) * np.var(b, ddof=1)) / (len(a) + len(b) - 2))
    return (np.mean(a) - np.mean(b)) / sp

def posthoc(test, samples):
    """Pairwise follow-up tests after a significant omnibus test."""
    rows = []
    if test == 'ANOVA':                                   # Tukey HSD
        res = stats.tukey_hsd(*samples)
        for i, j in PAIRS:
            rows.append(('Tukey HSD', i, j, float(np.mean(samples[i]) - np.mean(samples[j])), '', res.pvalue[i, j]))
    elif test == 'Welch ANOVA':                           # Games-Howell
        for i, j in PAIRS:
            a, b = samples[i], samples[j]
            va, vb = np.var(a, ddof=1) / len(a), np.var(b, ddof=1) / len(b)
            t = (np.mean(a) - np.mean(b)) / np.sqrt(va + vb)
            df = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1))
            p = stats.studentized_range.sf(abs(t) * np.sqrt(2), 3, df)
            rows.append(('Games-Howell', i, j, float(np.mean(a) - np.mean(b)), f't({df:.1f}) = {t:.2f}', p))
    else:                                                 # Dunn, Bonferroni-corrected
        allv = np.concatenate(samples); r = stats.rankdata(allv); N = len(allv)
        _, tie_counts = np.unique(allv, return_counts=True)
        tie = 1 - np.sum(tie_counts ** 3 - tie_counts) / (N ** 3 - N)
        idx = np.cumsum([0] + [len(s) for s in samples])
        mr = [r[idx[k]:idx[k + 1]].mean() for k in range(3)]
        for i, j in PAIRS:
            se = np.sqrt(tie * N * (N + 1) / 12 * (1 / len(samples[i]) + 1 / len(samples[j])))
            z = (mr[i] - mr[j]) / se
            rows.append(('Dunn (Bonferroni)', i, j, float(np.median(samples[i]) - np.median(samples[j])),
                         f'z = {z:.2f}', min(1.0, 2 * stats.norm.sf(abs(z)) * 3)))
    return [{'Method': m, 'Comparison': f'{GROUPS[i]} vs. {GROUPS[j]}', 'Difference': f'{dif:.2f}',
             'Statistic': st, 'p': fmt_p(p), "Cohen's d": f'{cohens_d(samples[i], samples[j]):.2f}'}
            for (m, i, j, dif, st, p) in rows]

# ------------------------------------------------------------------ main
def main(fs_path, blind_path, out, site_csv=None):
    os.makedirs(out, exist_ok=True)
    log = []

    fs = pd.read_csv(fs_path, na_values=['NA', ''], encoding='utf-8-sig', dtype=str)
    if 'session' not in fs.columns:
        sys.exit('\nERROR: no column "session" in the questionnaire file.\nColumns that could mark the visit: '
                 + str([c for c in fs.columns if re.search(r'sess|visit|time|zeit', c, re.I)])
                 + '\n-> Check this list (no data).')
    fs = fs[fs['session'] == 'PRE'].copy()
    fs['bids'] = fs['id'].str.replace('-', '', regex=False)

    bl = pd.read_excel(blind_path, dtype=str)
    bl.columns = [str(c).strip() for c in bl.columns]
    # find the three needed columns, whatever their exact spelling
    want = {'centre': ['centre', 'center', 'zentrum', 'site', 'standort'],
            'patno':  ['patno', 'pat_no', 'pat.no', 'pat. no', 'patient', 'patientno', 'id', 'nr'],
            'group':  ['group', 'gruppe', 'arm', 'allocation', 'randomisation', 'randomization']}
    norm = {c: re.sub(r'[^a-z]', '', c.lower()) for c in bl.columns}
    ren = {}
    for target, cands in want.items():
        hit = [c for c in bl.columns if norm[c] in [re.sub(r'[^a-z]', '', k) for k in cands]]
        if not hit:
            sys.exit(f'\nERROR: no column for "{target}" found in {blind_path}.\n'
                     f'Columns in the file: {list(bl.columns)}\n'
                     f'-> Check this list of column names (no data).')
        ren[hit[0]] = target
    bl = bl.rename(columns=ren)
    bl = bl[bl['centre'].notna() & bl['patno'].notna()].copy()
    bl['centre'] = bl['centre'].str.strip().str.replace('ü', 'ue')
    if bl['centre'].str.fullmatch(r'0?\d').all():          # centre already given as a number
        bl['centre_code'] = bl['centre'].str.zfill(2)
    else:
        bl['centre_code'] = bl['centre'].str.title().map(CENTRE)
    bl['bids'] = bl['centre_code'] + pd.to_numeric(bl['patno'].str.extract(r'(\d+)')[0]).astype('Int64').map(
        lambda v: f'{v:03d}' if pd.notna(v) else None)
    bl['arm'] = bl['group'].map(canon_group)
    log.append('Group labels in blinding file: ' + str(sorted(bl['group'].dropna().unique())))
    unmapped = bl.loc[bl['arm'].isna() & bl['group'].notna(), 'group'].unique()
    if len(unmapped): log.append('WARNING unmapped group labels: ' + str(list(unmapped)))

    ex = bl[bl['bids'].isin(EXCLUDED_QC)][['bids', 'arm']]
    log.append('QC-excluded participants (group, reason): ' + '; '.join(
        f"sub-{r.bids} {r.arm} ({EXCLUDED_QC[r.bids]})" for r in ex.itertuples()))
    d = pd.DataFrame({'bids': FINAL_IDS}).merge(bl[['bids', 'arm']], on='bids', how='left') \
                                           .merge(fs, on='bids', how='left')
    if site_csv:
        sc = pd.read_csv(site_csv, dtype=str)
        sc = sc[sc['ses'].str.strip() == '1'].copy()
        sc['bids'] = sc['sub'].str.replace('sub-', '', regex=False)
        t0 = dict(zip(sc['bids'], np.where(sc['Berlin'].str.strip() == '1', 'Berlin', 'Freiburg')))
        before = d['test_site'].copy() if 'test_site' in d else pd.Series(index=d.index, dtype=object)
        d['test_site'] = d['bids'].map(t0).fillna(before)
        changed = (d['test_site'] != before).sum()
        log.append(f'Scanning site taken from {os.path.basename(site_csv)} (T0 scanner): '
                   f'{d["bids"].isin(t0.keys()).sum()} of {len(d)} IDs found; {changed} differ from questionnaire test_site')
    log.append(f'Final sample: {len(d)} IDs; without group: {d.arm.isna().sum()}; without PRE row: {d["id"].isna().sum()}')
    log.append('Group sizes: ' + str(d['arm'].value_counts().reindex(GROUPS).to_dict()))
    if d.arm.isna().any(): log.append('IDs without group: ' + ', '.join(d.loc[d.arm.isna(), 'bids']))
    d = d[d.arm.notna()]
    n_g = d['arm'].value_counts().reindex(GROUPS)

    t1, shap, lev, outl, chi_ass, miss, post = [], [], [], [], [], [], []

    # ---------- continuous
    for col, lab in CONTINUOUS:
        x = pd.to_numeric(d[col], errors='coerce')
        samples = [x[d.arm == g].dropna().values for g in GROUPS]
        row = {'Variable': lab}
        for g, s in zip(GROUPS, samples):
            row[f'{g} (n = {n_g[g]})'] = f'{np.mean(s):.2f} ({np.std(s, ddof=1):.2f})' if len(s) else ''
        miss.append({'Variable': lab, **{g: len(s) for g, s in zip(GROUPS, samples)}})
        normal = True
        for g, s in zip(GROUPS, samples):
            if len(s) >= 3:
                W, p = stats.shapiro(s); normal &= p >= ALPHA
                shap.append({'Variable': lab, 'Group': g, 'n': len(s), 'W': f'{W:.3f}', 'p': fmt_p(p)})
            q1, q3 = np.percentile(s, [25, 75]); iqr = q3 - q1
            ids = d.loc[(d.arm == g) & x.notna() & ((x < q1 - 1.5 * iqr) | (x > q3 + 1.5 * iqr)), 'bids']
            outl.append({'Variable': lab, 'Group': g, 'Lower fence': f'{q1 - 1.5*iqr:.1f}',
                         'Upper fence': f'{q3 + 1.5*iqr:.1f}', 'n outliers': len(ids),
                         'IDs': ' '.join('sub-' + i for i in ids)})
        Lst, Lp = stats.levene(*samples, center='median')
        lev.append({'Variable': lab, 'F': f'{Lst:.2f}', 'df': f'2, {sum(map(len, samples)) - 3}', 'p': fmt_p(Lp)})
        N = sum(map(len, samples))
        if normal and Lp >= ALPHA:
            F, p = stats.f_oneway(*samples)
            grand = np.concatenate(samples); ss_b = sum(len(s) * (np.mean(s) - grand.mean()) ** 2 for s in samples)
            eta = ss_b / np.sum((grand - grand.mean()) ** 2)
            row.update({'Test': 'ANOVA', 'Statistic': f'F(2, {N-3}) = {F:.2f}', 'p': fmt_p(p), 'Effect size': 'η² = ' + f'{eta:.3f}'.lstrip('0')})
        elif normal:
            F, df1, df2, p = welch_anova(samples)
            Nw = sum(map(len, samples)); om = max(df1 * (F - 1) / (df1 * (F - 1) + Nw), 0)   # est. omega-squared for Welch
            row.update({'Test': 'Welch ANOVA', 'Statistic': f'F(2, {df2:.1f}) = {F:.2f}', 'p': fmt_p(p), 'Effect size': 'ω² = ' + f'{om:.3f}'.lstrip('0')})
        else:
            H, p = stats.kruskal(*samples)
            eps = H / ((N ** 2 - 1) / (N + 1))      # epsilon-squared, Tomczak & Tomczak (2014)
            row.update({'Test': 'Kruskal–Wallis', 'Statistic': f'H(2) = {H:.2f}', 'p': fmt_p(p), 'Effect size': 'ε² = ' + f'{max(eps, 0):.3f}'.lstrip('0')})
        if p < ALPHA:
            post += [{'Variable': lab, **r} for r in posthoc(row['Test'], samples)]
            log.append(f'Significant group difference in {lab} -> post-hoc tests in appB_posthoc.csv')
        t1.append(row)

    # ---------- categorical
    for col, lab in CATEGORICAL:
        sub = d[[col, 'arm']].dropna()
        if col == 'gender':
            n_div = (sub[col] == 'DIVERS').sum()
            if n_div: log.append(f'Gender: {n_div} participant(s) "diverse" excluded from the gender test (reported in table note).')
            sub = sub[sub[col] != 'DIVERS']
        ct = pd.crosstab(sub[col], sub['arm']).reindex(columns=GROUPS, fill_value=0)
        miss.append({'Variable': lab, **{g: int(ct[g].sum()) for g in GROUPS}})
        chi, p_asym, dof, exp = stats.chi2_contingency(ct.values, correction=False)
        small = (exp < 5).sum(); pct = 100 * small / exp.size
        chi_ass.append({'Variable': lab, 'Cells': exp.size, 'Min. expected': f'{exp.min():.2f}',
                        'Cells < 5': f'{small} ({pct:.0f}%)'})
        if pct > 20 or exp.min() < 1:
            chi, p = perm_chi2(ct.values); test = 'χ² (Monte Carlo)'
        else:
            p = p_asym; test = 'χ²'
        V = np.sqrt(chi / (ct.values.sum() * (min(ct.shape) - 1)))
        if p < ALPHA:                                    # pairwise chi2 tests, Bonferroni-corrected
            for i, j in PAIRS:
                sub2 = ct[[GROUPS[i], GROUPS[j]]]
                c2, p2, _, _ = stats.chi2_contingency(sub2.values, correction=False)
                post.append({'Variable': lab, 'Method': 'χ² (Bonferroni)', 'Comparison': f'{GROUPS[i]} vs. {GROUPS[j]}',
                             'Difference': '', 'Statistic': f'χ²(1) = {c2:.2f}', 'p': fmt_p(min(1.0, 3 * p2)),
                             "Cohen's d": ''})
            log.append(f'Significant group difference in {lab} -> post-hoc tests in appB_posthoc.csv')
        for i, lev_name in enumerate(ct.index):
            row = {'Variable': f'{lab}: {LEVEL_LABELS.get(lev_name, lev_name)}'}
            for g in GROUPS:
                k = ct.loc[lev_name, g]; tot = ct[g].sum()
                row[f'{g} (n = {n_g[g]})'] = f'{k} ({100*k/tot:.1f}%)' if tot else ''
            if i == 0:
                row.update({'Test': test, 'Statistic': f'χ²({dof}) = {chi:.2f}', 'p': fmt_p(p), 'Effect size': 'V = ' + f'{V:.2f}'.lstrip('0')})
            else:
                row.update({'Test': '', 'Statistic': '', 'p': '', 'Effect size': ''})
            t1.append(row)

    # ---------- write
    out_t1 = pd.DataFrame(t1)
    out_t1.to_csv(os.path.join(out, 'table1_baseline.csv'), index=False)
    to_tex(out_t1, os.path.join(out, 'table1_baseline.tex'),
           'Baseline characteristics of the final sample by treatment group', 'tab:baseline')
    for df, name, cap, lab in [
        (pd.DataFrame(shap), 'appB_shapiro', 'Shapiro--Wilk tests of normality by variable and group', 'tab:appB_shapiro'),
        (pd.DataFrame(lev), 'appB_levene', 'Levene tests (median-centred) for homogeneity of variance', 'tab:appB_levene'),
        (pd.DataFrame(outl), 'appB_outliers_iqr', 'Outliers according to the 1.5 $\\times$ IQR rule', 'tab:appB_outliers'),
        (pd.DataFrame(chi_ass), 'appB_chi2_assumptions', 'Expected cell frequencies for $\\chi^2$ tests', 'tab:appB_chi2')]:
        df.to_csv(os.path.join(out, name + '.csv'), index=False)
        to_tex(df, os.path.join(out, name + '.tex'), cap, lab)
    pd.DataFrame(post).to_csv(os.path.join(out, 'appB_posthoc.csv'), index=False)
    pd.DataFrame(miss).to_csv(os.path.join(out, 'missing_values.csv'), index=False)
    open(os.path.join(out, 'run_log.txt'), 'w').write('\n'.join(log) + '\n')
    print('\n'.join(log)); print('\nTable 1:'); print(out_t1.to_string(index=False))
    print(f'\nAll files written to: {os.path.abspath(out)}')

if __name__ == '__main__':
    if len(sys.argv) not in (4, 5):
        print(__doc__); sys.exit(1)
    main(*sys.argv[1:])
