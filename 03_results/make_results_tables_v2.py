"""Results tables (v2, 06.12.2026). One row per significant cluster with
contrast, peak region, hemisphere, k, x y z, t/F, p (cluster FWE) and cluster composition
(% of volume, Neuromorphometrics >= 5 %). Group-level input only:
  N108_peaks.csv (SPM tables; cluster pFWE)  +  N108_cluster_composition_all.csv (cluster_composition_all.m)
Outputs: table2_interaction.tex (float), table3_hypotheses.tex, appendixC1_followups.tex,
         appendixC2_main_baseline.tex (longtables), missing_composition.txt
Needs \\usepackage{longtable,array,booktabs} (already in main.tex).
"""
import os
import re
import pandas as pd

P = pd.read_csv('N108_peaks.csv')
comp_file = next(f for f in ('N108_cluster_composition_all.csv', 'N108_cluster_composition.csv') if os.path.exists(f))
C = pd.read_csv(comp_file)

pk = (P.sort_values(['model', 'contrast_no', 'cluster', 'peak_stat'], ascending=[True, True, True, False])
        .groupby(['model', 'contrast_no', 'cluster'], as_index=False).first())
pk = pk[pk.cluster_sig == 1]                       # cluster pFWE < .05 (SPM results table)
D = pk.merge(C[['model', 'contrast', 'peak_x', 'peak_y', 'peak_z', 'composition']],
             left_on=['model', 'contrast', 'x', 'y', 'z'], right_on=['model', 'contrast', 'peak_x', 'peak_y', 'peak_z'],
             how='left')
miss = D[D.composition.isna()]
open('missing_composition.txt', 'w').write(miss[['model', 'contrast', 'x', 'y', 'z', 'k']].to_string(index=False) + '\n')

MODELS = {'01_Happy_gt_baseline': 'Happy $>$ baseline', '02_Neutral_gt_baseline': 'Neutral $>$ baseline',
          '03_Angry_gt_baseline': 'Angry $>$ baseline', '04_Happy_gt_Neutral': 'Happy $>$ neutral',
          '05_Angry_gt_Neutral': 'Angry $>$ neutral', '06_Happy_gt_Angry': 'Happy $>$ angry'}

# abbreviations for regions without a Neuromorphometrics abbreviation
EXTRA = {'Cerebral White Matter': ('WM', 'cerebral white matter'),
         'Cerebellum White Matter': ('CbWM', 'cerebellar white matter'),
         'Cerebellum Exterior': ('Cb', 'cerebellar cortex'),
         'Cerebellar Vermal Lobules VIII-X': ('Verm', 'cerebellar vermis (lobules VIII--X)'),
         'Thalamus Proper': ('Thal', 'thalamus'), 'Lateral Ventricle': ('LV', 'lateral ventricle'),
         'Ventral DC': ('VDC', 'ventral diencephalon'), '3rd Ventricle': ('3V', 'third ventricle'),
         'Brain Stem': ('BS', 'brain stem'), 'Caudate': ('Caud', 'caudate'), 'Putamen': ('Put', 'putamen'),
         'Pallidum': ('Pal', 'pallidum'), 'Amygdala': ('Amy', 'amygdala'), 'Hippocampus': ('Hip', 'hippocampus'),
         'Unlabeled': ('unl.', 'unlabeled (outside atlas labels)'), 'Unknown': ('unl.', 'unlabeled (outside atlas labels)')}
USED = {}


def split_hemi(s):
    s = str(s).strip()
    for h, a in (('Right ', 'R'), ('Left ', 'L')):
        if s.startswith(h):
            return a, s[len(h):]
    return None, s


def abbr_full(name):
    if name in EXTRA:
        return EXTRA[name]
    m = re.match(r'^(\S+) (.+)$', name)
    return (m.group(1), m.group(2)) if m else (name, name)


def peak_cells(lbl, x):
    h, name = split_hemi(lbl)
    if h is None:
        h = 'R' if x > 0 else ('L' if x < 0 else 'M')
    if name in ('Unknown', 'Unlabeled'):
        return 'unlabeled', h
    return abbr_full(name)[1], h


def comp_cell(comp, peak_h):
    if pd.isna(comp):
        return '\\textit{pending}'
    out = []
    for part in str(comp).split('; '):
        m = re.match(r'(.*) \(([\d.]+)%\)$', part)
        if not m:
            continue
        h, name = split_hemi(m.group(1))
        a, f = abbr_full(name)
        USED[a] = f
        out.append(f'{h + " " if h and h != peak_h else ""}{a} {float(m.group(2)):.0f}')
    return ', '.join(out)


def p(x):
    return '$<$ .001' if x < .001 else f'{x:.3f}'.lstrip('0')


def rows(model, contrast, label):
    t = D[(D.model == model) & (D.contrast == contrast)].sort_values('peak_stat', ascending=False)
    if t.empty:
        return [f'{label} & \\multicolumn{{9}}{{l}}{{no suprathreshold clusters}} \\\\']
    out = []
    for i, (_, r) in enumerate(t.iterrows()):
        reg, h = peak_cells(r.label, r.x)
        out.append(f'{label if i == 0 else ""} & {reg} & {h} & {int(r.k)} & {int(r.x)} & {int(r.y)} & {int(r.z)} & '
                   f'{r.peak_stat:.2f} & {p(r.cluster_pFWE)} & {comp_cell(r.composition, h)} \\\\')
    return out


COLS = ('@{}>{\\raggedright\\arraybackslash}p{2.75cm}>{\\raggedright\\arraybackslash}p{2.3cm}'
        'crrrrrr>{\\raggedright\\arraybackslash}p{3.05cm}@{}')


def header(stat):
    return [' & & & & \\multicolumn{3}{c}{MNI} & & & \\\\', '\\cmidrule(lr){5-7}',
            f'Contrast & Peak region & H & $k$ & $x$ & $y$ & $z$ & {stat} & $p_{{\\mathrm{{FWE}}}}$ & '
            'Composition (\\%) \\\\']


SHORT = ('Thresholds, peak region, and composition as in Table~\\ref{tab:interaction}. H = hemisphere; R = right; L = left.')
BASE = ('Clusters formed at $p < .001$ (uncorrected), $k \\geq 50$ voxels; $p_{\\mathrm{FWE}}$ = cluster-level '
        'family-wise error corrected $p$. Peak region = Neuromorphometrics label (SPM12) at the peak voxel; '
        'composition = share of the cluster volume per Neuromorphometrics region (regions $\\geq$ 5\\%), listed in '
        'the hemisphere of the peak unless marked. Coordinates in MNI space. H = hemisphere; R = right; L = left; '
        'M = midline.')


def legend():
    items = sorted(USED.items(), key=lambda kv: kv[0].lower())
    return ' Abbreviations: ' + '; '.join(f'{a} = {f}' for a, f in items) + '.'


def float_table(caption, label, stat, body, note):
    return '\n'.join(['\\begin{table}[H]', f'\\caption{{{caption}}}', f'\\label{{{label}}}', '\\footnotesize',
                      f'\\begin{{tabular}}{{{COLS}}}', '\\toprule'] + header(stat) + ['\\midrule'] + body +
                     ['\\bottomrule', '\\end{tabular}', f'{{\\linespread{{1}}\\selectfont\\tablenote{{{note}}}\\par}}', '\\end{table}']) + '\n'


def long_table(caption, label, stat, body, note):
    h = header(stat)
    return '\n'.join(['{\\footnotesize', '\\setlength{\\LTcapwidth}{\\textwidth}',
                      f'\\begin{{longtable}}{{{COLS}}}', f'\\caption{{{caption}}}\\label{{{label}}} \\\\',
                      '\\toprule'] + h + ['\\midrule', '\\endfirsthead',
                      '\\multicolumn{10}{@{}l}{\\textit{Table \\thetable\\ (continued)}} \\\\', '\\toprule'] +
                     h + ['\\midrule', '\\endhead', '\\bottomrule', '\\endfoot'] + body +
                     ['\\midrule', f'\\multicolumn{{10}}{{@{{}}p{{\\linewidth}}@{{}}}}{{\\linespread{{1}}\\selectfont\\textit{{Note.}} {note}}} \\\\',
                      '\\end{longtable}', '}']) + '\n'


def block(models, groups, bold_model=True):
    body = []
    style = '\\textbf' if bold_model else '\\textit'
    for m in models:
        body.append(f'\\multicolumn{{10}}{{@{{}}l}}{{{style}{{{MODELS[m]}}}}} \\\\')
        for sec, cons in groups:
            if sec:
                body.append(f'\\multicolumn{{10}}{{@{{}}l}}{{\\textit{{{sec}}}}} \\\\')
            for con, lab in cons:
                body += rows(m, con, lab)
        body.append('\\addlinespace')
    return body[:-1]


# ---------- Table 2: interaction (float, main text) ----------
USED.clear()
body = []
for m in list(MODELS)[:3]:
    body += rows(m, 'Interaction_Group_x_Time', MODELS[m])
    body.append('\\addlinespace')
open('table2_interaction.tex', 'w').write(float_table(
    'Group $\\times$ Time Interaction: Significant Clusters', 'tab:interaction', '$F$', body[:-1],
    '$F(2, 208)$. ' + BASE + ' No Group $\\times$ Time interaction was found for happy $>$ neutral, angry $>$ neutral, '
    'or happy $>$ angry.' + legend()))

# ---------- Table 3: hypothesis tests (main text) ----------
USED.clear()
HYP = [('H1: Change in FASTER vs.\\ TAU ($\\Delta$FASTER $>$ $\\Delta$TAU)', 'FASTER_DIFF_gt_TAU_DIFF'),
       ('H2: Change in FASTER vs.\\ SCOTT\\&EVA ($\\Delta$FASTER $>$ $\\Delta$SCOTT\\&EVA)', 'FASTER_DIFF_gt_SCOTT_DIFF')]
body = []
for sec, con in HYP:
    body.append(f'\\multicolumn{{10}}{{@{{}}l}}{{\\textit{{{sec}}}}} \\\\')
    for m in list(MODELS)[:3]:
        body += rows(m, con, MODELS[m])
    body.append('\\addlinespace')
open('table3_hypotheses.tex', 'w').write(long_table(
    'Hypothesis Tests: Differences in Pre--Post Change Between Groups', 'tab:hypotheses', '$t$', body[:-1],
    '$t(208)$. $\\Delta$ = pre--post change (T1 $-$ T0). $\\Delta$SCOTT\\&EVA vs.\\ $\\Delta$TAU (both '
    'directions), $\\Delta$FASTER $<$ $\\Delta$TAU, and $\\Delta$FASTER $<$ $\\Delta$SCOTT\\&EVA showed no '
    'suprathreshold clusters (all tests: Table~\\ref{tab:appC_followups}). ' + SHORT + legend()))

# ---------- Appendix C.1: all follow-ups ----------
USED.clear()
FU = [('Within-group change', [('FASTER_POST_gt_PRE', 'FASTER: T1 $>$ T0'), ('FASTER_PRE_gt_POST', 'FASTER: T0 $>$ T1'),
                               ('SCOTT_POST_gt_PRE', 'SCOTT\\&EVA: T1 $>$ T0'), ('SCOTT_PRE_gt_POST', 'SCOTT\\&EVA: T0 $>$ T1'),
                               ('TAU_POST_gt_PRE', 'TAU: T1 $>$ T0'), ('TAU_PRE_gt_POST', 'TAU: T0 $>$ T1')]),
      ('H1: Intervention vs.\\ TAU', [('FASTER_DIFF_gt_TAU_DIFF', '$\\Delta$FASTER $>$ $\\Delta$TAU'),
                                     ('FASTER_DIFF_lt_TAU_DIFF', '$\\Delta$FASTER $<$ $\\Delta$TAU'),
                                     ('SCOTT_DIFF_gt_TAU_DIFF', '$\\Delta$SCOTT\\&EVA $>$ $\\Delta$TAU'),
                                     ('SCOTT_DIFF_lt_TAU_DIFF', '$\\Delta$SCOTT\\&EVA $<$ $\\Delta$TAU')]),
      ('H2: FASTER vs.\\ SCOTT\\&EVA', [('FASTER_DIFF_gt_SCOTT_DIFF', '$\\Delta$FASTER $>$ $\\Delta$SCOTT\\&EVA'),
                                       ('FASTER_DIFF_lt_SCOTT_DIFF', '$\\Delta$FASTER $<$ $\\Delta$SCOTT\\&EVA')]),
      ('Exploratory', [('EXPLORATORY_FASTERplusSCOTT_gt_TAU_change', '$\\Delta$Interventions $>$ $\\Delta$TAU')])]
open('appendixC1_followups.tex', 'w').write(long_table(
    'All Follow-Up $t$ Tests for Contrasts With a Significant Group $\\times$ Time Interaction', 'tab:appC_followups',
    '$t$', block(list(MODELS)[:3], FU), '$t(208)$; one-sided contrasts, tested in both directions. $\\Delta$ = '
    'pre--post change (T1 $-$ T0); $\\Delta$Interventions = combined change of FASTER and SCOTT\\&EVA. ' + SHORT + legend()))

# ---------- Appendix C.2: main effects and baseline ----------
USED.clear()
AC = [(None, [('Main_effect_Time', 'Time ($F$)'), ('POST_gt_PRE_allGroups', 'T1 $>$ T0 ($t$)'),
              ('PRE_gt_POST_allGroups', 'T0 $>$ T1 ($t$)'), ('Main_effect_Group', 'Group ($F$)'),
              ('BASELINE_Group_T0', 'Group at T0 ($F$)')])]
open('appendixC2_main_baseline.tex', 'w').write(long_table(
    'Main Effects of Time and Group and Group Differences at Baseline', 'tab:appC_main', '$F$/$t$',
    block(list(MODELS), AC, bold_model=False),
    '$F(1, 208)$ for Time, $F(2, 208)$ for Group and Group at T0; $t(208)$. Because the $F$ test for group differences '
    'at T0 was not significant in any contrast, pairwise T0 comparisons were not interpreted. ' + SHORT + legend()))
print('composition file:', comp_file, '| missing:', len(miss))
