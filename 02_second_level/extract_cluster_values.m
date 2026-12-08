function extract_cluster_values(variantName, conName)
% extract_cluster_values('N108')   (default contrast: Interaction_Group_x_Time)
% For every cluster with cluster-level FWE p < .05 (p < .001, k >= 50) in models 01-06:
% mean first-level contrast value per participant and session
%   (a) over all voxels of the cluster
%   (b) in a sphere (cfg.sphereMM) around the cluster peak, inside the analysis mask.
% For the pre-post plot only (the cluster was selected with the same data -> no further tests).
% NEEDS the first-level con images (server or local copy).
% Output: <outDir>/tables/<variant>_cluster_values.csv  (contains IDs and groups: local only)

if nargin < 2, conName = 'Interaction_Group_x_Time'; end
cfg = aat_config();
V = cfg.variant.(variantName);
l2base = fullfile(cfg.l2root, V.folder);
tabDir = fullfile(cfg.outDir, 'tables'); if ~exist(tabDir, 'dir'), mkdir(tabDir); end
here = pwd; cleanup = onCleanup(@() cd(here));
groupNames = {'FASTER', 'SCOTT&EVA', 'TAU'}; timeNames = {'T0', 'T1'};

spm('defaults', 'FMRI');
spm_get_defaults('cmdline', true);
outFile = fullfile(tabDir, sprintf('%s_cluster_values.csv', variantName));
fid = fopen(outFile, 'w');
fprintf(fid, 'variant,model,contrast,cluster,peak_x,peak_y,peak_z,k,roi,n_voxels,sub,group,time,value\n');

for m = 1:size(cfg.contrasts, 1)
    swd = fullfile(l2base, cfg.contrasts{m, 1});
    if ~exist(fullfile(swd, 'SPM.mat'), 'file'), continue; end
    S = load(fullfile(swd, 'SPM.mat')); SPM0 = S.SPM;
    Ic = find(strcmp({SPM0.xCon.name}, conName));
    if isempty(Ic), fprintf('%s: contrast %s not found\n', cfg.contrasts{m, 1}, conName); continue; end
    xSPM = struct('swd', swd, 'title', '', 'Ic', Ic(end), 'n', 1, 'Im', [], 'pm', [], 'Ex', [], ...
                  'u', cfg.pVoxel, 'k', cfg.kMin, 'thresDesc', 'none');
    [SPM, xSPM] = spm_getSPM(xSPM);
    if isempty(xSPM.Z), fprintf('%s: no clusters\n', cfg.contrasts{m, 1}); continue; end
    TabDat = spm_list('Table', xSPM);
    A = spm_clusters(xSPM.XYZ);

    % scan -> participant, group, time
    nScan = numel(SPM.xY.VY);
    sub = cell(nScan, 1); g = zeros(nScan, 1); t = zeros(nScan, 1);
    for i = 1:nScan
        tok = regexp(SPM.xY.VY(i).fname, 'sub-\d+', 'match');
        sub{i} = tok{end};
        cellNo = find(SPM.xX.X(i, 1:6) ~= 0, 1);
        g(i) = ceil(cellNo / 2); t(i) = mod(cellNo - 1, 2) + 1;
    end

    % in-mask voxels in mm (for the sphere)
    XYZmask   = SPM.xVol.XYZ;
    XYZmaskmm = SPM.xVol.M(1:3, :) * [XYZmask; ones(1, size(XYZmask, 2))];

    clu = 0;
    for r = 1:size(TabDat.dat, 1)
        if isempty(TabDat.dat{r, 3}), continue; end          % only the first row of each cluster
        clu = clu + 1;
        if TabDat.dat{r, 3} >= cfg.pCluster, continue; end   % only FWE-significant clusters
        pk = TabDat.dat{r, 12}; k = TabDat.dat{r, 5};
        [~, vox] = min(sum((xSPM.XYZmm - pk).^2, 1));
        rois = {'cluster', xSPM.XYZ(:, A == A(vox));
                sprintf('sphere%dmm', cfg.sphereMM), XYZmask(:, sqrt(sum((XYZmaskmm - pk).^2, 1)) <= cfg.sphereMM)};
        for q = 1:size(rois, 1)
            Y = spm_get_data(SPM.xY.VY, rois{q, 2});
            val = mean(Y, 2, 'omitnan');
            for i = 1:nScan
                fprintf(fid, '%s,%s,%s,%d,%d,%d,%d,%d,%s,%d,%s,%s,%s,%.6f\n', variantName, cfg.contrasts{m, 1}, ...
                    conName, clu, round(pk(1)), round(pk(2)), round(pk(3)), k, rois{q, 1}, size(rois{q, 2}, 2), ...
                    sub{i}, groupNames{g(i)}, timeNames{t(i)}, val(i));
            end
            % descriptive cell means for a quick look
            fprintf('%s cluster %d [%d %d %d] k = %d, %s (%d voxels): ', cfg.contrasts{m, 1}, clu, ...
                    round(pk(1)), round(pk(2)), round(pk(3)), k, rois{q, 1}, size(rois{q, 2}, 2));
            for gg = 1:3
                fprintf('%s T0 %.3f / T1 %.3f   ', groupNames{gg}, mean(val(g == gg & t == 1)), mean(val(g == gg & t == 2)));
            end
            fprintf('\n');
        end
    end
end
fclose(fid);
fprintf('\nWritten: %s\n', outFile);
end
