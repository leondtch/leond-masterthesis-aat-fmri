% cluster_composition_all.m
% Neuromorphometrics composition (% of cluster volume, regions >= 5 %) for every
% significant cluster (p < .001 uncorrected, k >= 50, cluster-level FWE p < .05)
% in all six Level-2 models. Group-level output only -> safe to upload.
%
% Run in MATLAB with SPM12 on the path:  run('cluster_composition_all.m')
% Output: N108_cluster_composition_all.csv in OUTDIR

% EDIT: level-2 folder (contains the six model folders 01_... to 06_...) and output folder
LEVEL2 = fullfile('PATH', 'TO', 'RFX_AAT_FullFactorial_N108_explicitMask');
OUTDIR = fullfile('PATH', 'TO', 'AAT_results_2026-12', 'tables');
MINPCT = 5;

spm('defaults','fmri');
spm_get_defaults('cmdline', true);

% ---- atlas (ships with SPM12: spm12/tpm/labels_Neuromorphometrics.nii + .xml)
xA = [];
for nm = {'neuromorphometrics','Neuromorphometrics'}
    try, xA = spm_atlas('load', nm{1}); break; catch, end
end
if isempty(xA), error('Neuromorphometrics atlas not found via spm_atlas.'); end
VA   = xA.VA(1);
lidx = [xA.labels.index];
lnam = {xA.labels.name};

% ---- models
d = dir(fullfile(LEVEL2, '0*'));
d = d([d.isdir]);
if isempty(d), error('No model folders found in %s', LEVEL2); end

fid = fopen(fullfile(OUTDIR, 'N108_cluster_composition_all.csv'), 'w');
fprintf(fid, 'model,contrast_no,contrast,cluster_k,FWEc_k,peak_stat,peak_x,peak_y,peak_z,composition\n');

for m = 1:numel(d)
    swd = fullfile(LEVEL2, d(m).name);
    S   = load(fullfile(swd, 'SPM.mat'));
    nC  = numel(S.SPM.xCon);
    for c = 1:nC
        xSPM = struct('swd', swd, 'Ic', c, 'Im', [], 'pm', [], 'Ex', [], 'n', 1, ...
                      'title', '', 'thresDesc', 'none', 'u', 0.001, 'k', 50, ...
                      'units', {{'mm','mm','mm'}});
        try
            [SPM, xSPM] = spm_getSPM(xSPM);
        catch err
            fprintf('skip %s con %d: %s\n', d(m).name, c, err.message); continue
        end
        if isempty(xSPM.XYZ), continue, end
        FWEc = xSPM.uc(3);                       % cluster extent for FWE p < .05
        A    = spm_clusters(xSPM.XYZ);
        for a = unique(A)
            in = (A == a);
            k  = sum(in);
            % keep all clusters >= 50 voxels; significance (cluster pFWE) is taken from N108_peaks.csv
            [pk, ip] = max(xSPM.Z(in));
            mm  = xSPM.XYZmm(:, in);
            pmm = mm(:, ip);
            % sample atlas (nearest neighbour) at every cluster voxel
            vx  = VA.mat \ [mm; ones(1, k)];
            lab = spm_sample_vol(VA, vx(1,:), vx(2,:), vx(3,:), 0);
            [u, ~, j] = unique(lab);
            cnt = accumarray(j(:), 1);
            [cnt, o] = sort(cnt, 'descend'); u = u(o);
            parts = {};
            for q = 1:numel(u)
                pct = 100 * cnt(q) / k;
                if pct < MINPCT, continue, end
                hit = find(lidx == u(q), 1);
                if isempty(hit), name = 'Unlabeled'; else, name = lnam{hit}; end
                parts{end+1} = sprintf('%s (%.1f%%)', name, pct); %#ok<AGROW>
            end
            fprintf(fid, '%s,%d,%s,%d,%d,%.3f,%d,%d,%d,"%s"\n', d(m).name, c, S.SPM.xCon(c).name, ...
                    k, round(FWEc), pk, round(pmm(1)), round(pmm(2)), round(pmm(3)), strjoin(parts, '; '));
        end
    end
    fprintf('done: %s\n', d(m).name);
end
fclose(fid);
fprintf('\nWritten: %s\n', fullfile(OUTDIR, 'N108_cluster_composition_all.csv'));
