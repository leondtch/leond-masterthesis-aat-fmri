function export_level2_results(variantName)
% export_level2_results('N108')
% For all six models and all 33 contrasts (p < .001 uncorrected, k >= 50):
%   tables/<variant>_peaks.csv     every reported peak (up to 3 per cluster, 8 mm apart) with
%                                  cluster- and peak-level statistics and Neuromorphometrics label
%   tables/<variant>_models.csv    df, smoothness (FWHM), cluster-extent threshold for FWE, mask size
%   maps/<variant>/*.nii           maps containing only the clusters with cluster-level FWE p < .05
% Works on copied level-2 folders as well (e.g. at home): only the level-2 folder is needed.

cfg = aat_config();
V = cfg.variant.(variantName);
l2base = fullfile(cfg.l2root, V.folder);
tabDir = fullfile(cfg.outDir, 'tables');            if ~exist(tabDir, 'dir'), mkdir(tabDir); end
mapDir = fullfile(cfg.outDir, 'maps', variantName); if ~exist(mapDir, 'dir'), mkdir(mapDir); end
here = pwd; cleanup = onCleanup(@() cd(here));       % spm_getSPM changes the directory

spm('defaults', 'FMRI');
spm_get_defaults('cmdline', true);
try
    xA = spm_atlas('load', 'Neuromorphometrics');
catch
    xA = []; fprintf('Neuromorphometrics atlas not available - labels left empty.\n');
end

fP = fopen(fullfile(tabDir, [variantName '_peaks.csv']), 'w');
fprintf(fP, ['variant,model,contrast_no,contrast,stat,df1,df2,cluster,cluster_pFWE,cluster_qFDR,k,' ...
             'cluster_punc,cluster_sig,peak_pFWE,peak_qFDR,peak_stat,peak_Z,peak_punc,x,y,z,label\n']);
fM = fopen(fullfile(tabDir, [variantName '_models.csv']), 'w');
fprintf(fM, 'variant,model,contrast_no,contrast,stat,df1,df2,FWHM_x_mm,FWHM_y_mm,FWHM_z_mm,FWEc_k,mask_voxels,n_clusters,n_sig_clusters\n');

for m = 1:size(cfg.contrasts, 1)
    swd = fullfile(l2base, cfg.contrasts{m, 1});
    if ~exist(fullfile(swd, 'SPM.mat'), 'file')
        fprintf('%s: no SPM.mat - skipped\n', swd); continue
    end
    S = load(fullfile(swd, 'SPM.mat'));
    nMask = nnz(spm_read_vols(spm_vol(fullfile(swd, 'mask.nii'))) > 0);
    fprintf('\n===== %s %s: %d contrasts, mask %d voxels =====\n', variantName, cfg.contrasts{m, 1}, numel(S.SPM.xCon), nMask);

    for Ic = 1:numel(S.SPM.xCon)
        cname = S.SPM.xCon(Ic).name;
        xSPM = struct('swd', swd, 'title', '', 'Ic', Ic, 'n', 1, 'Im', [], 'pm', [], 'Ex', [], ...
                      'u', cfg.pVoxel, 'k', cfg.kMin, 'thresDesc', 'none');
        try
            [~, xSPM] = spm_getSPM(xSPM);
        catch ME
            fprintf('%-44s ERROR: %s\n', cname, ME.message); continue
        end
        df = xSPM.df; FWHMmm = xSPM.FWHM .* xSPM.VOX;
        FWEc = NaN; try, FWEc = xSPM.uc(3); end %#ok<TRYNC>
        nClu = 0; nSig = 0; sigPeaks = zeros(3, 0);
        if ~isempty(xSPM.Z)
            TabDat = spm_list('Table', xSPM);
            clu = 0; cp = NaN; cq = NaN; ck = NaN; cu = NaN; csig = 0;
            for r = 1:size(TabDat.dat, 1)
                if ~isempty(TabDat.dat{r, 3})        % first row of a new cluster
                    clu = clu + 1;
                    cp = TabDat.dat{r, 3}; cq = num(TabDat.dat{r, 4}); ck = TabDat.dat{r, 5}; cu = TabDat.dat{r, 6};
                    csig = cp < cfg.pCluster;
                    if csig, sigPeaks(:, end+1) = TabDat.dat{r, 12}; end %#ok<AGROW>
                end
                xyz = TabDat.dat{r, 12};
                lab = '';
                if ~isempty(xA)
                    try, lab = spm_atlas('query', xA, xyz(:)); end %#ok<TRYNC>
                end
                fprintf(fP, '%s,%s,%d,%s,%s,%g,%g,%d,%.4f,%.4f,%d,%.6f,%d,%.4f,%.4f,%.3f,%.3f,%.3g,%d,%d,%d,"%s"\n', ...
                    variantName, cfg.contrasts{m, 1}, Ic, cname, xSPM.STAT, df(1), df(2), clu, cp, cq, ck, cu, csig, ...
                    num(TabDat.dat{r, 7}), num(TabDat.dat{r, 8}), TabDat.dat{r, 9}, TabDat.dat{r, 10}, ...
                    TabDat.dat{r, 11}, round(xyz(1)), round(xyz(2)), round(xyz(3)), lab);
            end
            nClu = clu; nSig = size(sigPeaks, 2);
        end
        fprintf(fM, '%s,%s,%d,%s,%s,%g,%g,%.2f,%.2f,%.2f,%g,%d,%d,%d\n', variantName, cfg.contrasts{m, 1}, ...
                Ic, cname, xSPM.STAT, df(1), df(2), FWHMmm(1), FWHMmm(2), FWHMmm(3), FWEc, nMask, nClu, nSig);
        fprintf('%2d %-44s clusters: %d, FWE-significant: %d\n', Ic, cname, nClu, nSig);

        % map with the FWE-significant clusters only
        if nSig > 0
            A = spm_clusters(xSPM.XYZ);
            keepLab = zeros(1, nSig);
            for j = 1:nSig
                [~, vox] = min(sum((xSPM.XYZmm - sigPeaks(:, j)).^2, 1));
                keepLab(j) = A(vox);
            end
            keep = ismember(A, keepLab);
            fname = fullfile(mapDir, sprintf('%s_%s_con%02d_%s_p001_k50_clusterFWE.nii', ...
                    variantName, cfg.contrasts{m, 1}(1:2), Ic, cname));
            spm_write_filtered(xSPM.Z(keep), xSPM.XYZ(:, keep), xSPM.DIM, xSPM.M, ...
                sprintf('%s %s %s p<.001 k>=50 clusterFWE<.05', variantName, cfg.contrasts{m, 1}, cname), fname);
        end
    end
end
fclose(fP); fclose(fM);
fprintf('\nWritten: %s\n         %s\n         maps in %s\n', fullfile(tabDir, [variantName '_peaks.csv']), ...
        fullfile(tabDir, [variantName '_models.csv']), mapDir);
end

function v = num(x)
% empty table cells -> NaN
if isempty(x), v = NaN; else, v = x; end
end
