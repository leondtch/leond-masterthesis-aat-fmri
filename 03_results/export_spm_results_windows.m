% export_spm_results_windows.m
% Appendix C3: unedited exports of the SPM12 Results window (glass brain, design matrix,
% contrast, results table) for the Group x Time interaction (con 3), H1 (con 20,
% FASTER_DIFF > TAU_DIFF) and H2 (con 18, FASTER_DIFF > SCOTT_DIFF) of the three
% face > baseline models. Threshold: p < .001 (uncorrected), k >= 50.
% Run in MATLAB after `spm fmri` (the SPM windows must exist).

% EDIT: level-2 folder (contains 01_... to 06_...) and output folder for the PNG files
base = fullfile('PATH', 'TO', 'RFX_AAT_FullFactorial_N108_explicitMask');
out  = fullfile('PATH', 'TO', 'figures', 'appendixC_spm');
if ~exist(out, 'dir'), mkdir(out); end

jobs = { '01_Happy_gt_baseline',   3,  'C3a_happy_interaction';
         '01_Happy_gt_baseline',   20, 'C3b_happy_H1_FASTERdiff_gt_TAUdiff';
         '01_Happy_gt_baseline',   18, 'C3c_happy_H2_FASTERdiff_gt_SCOTTdiff';
         '02_Neutral_gt_baseline', 3,  'C3d_neutral_interaction';
         '02_Neutral_gt_baseline', 20, 'C3e_neutral_H1_FASTERdiff_gt_TAUdiff';
         '02_Neutral_gt_baseline', 18, 'C3f_neutral_H2_FASTERdiff_gt_SCOTTdiff';
         '03_Angry_gt_baseline',   3,  'C3g_angry_interaction';
         '03_Angry_gt_baseline',   20, 'C3h_angry_H1_FASTERdiff_gt_TAUdiff';
         '03_Angry_gt_baseline',   18, 'C3i_angry_H2_FASTERdiff_gt_SCOTTdiff' };

for j = 1:size(jobs, 1)
    d   = dir(fullfile(base, [jobs{j, 1}(1:3) '*']));
    swd = fullfile(base, d(1).name);
    S   = load(fullfile(swd, 'SPM.mat'));
    xSPM = struct('swd', swd, 'Ic', jobs{j, 2}, 'Im', [], 'pm', [], 'Ex', [], 'n', 1, ...
                  'title', S.SPM.xCon(jobs{j, 2}).name, 'thresDesc', 'none', 'u', 0.001, 'k', 50, ...
                  'units', {{'mm', 'mm', 'mm'}});
    [hReg, xSPM] = spm_results_ui('Setup', xSPM);
    spm_list('List', xSPM, hReg);
    print(spm_figure('FindWin', 'Graphics'), fullfile(out, [jobs{j, 3} '.png']), '-dpng', '-r200');
    fprintf('saved: %s\n', jobs{j, 3});
end
