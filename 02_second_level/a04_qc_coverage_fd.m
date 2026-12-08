%% a04_qc_coverage_fd.m
% QC documentation for single participants (cfg.qcDoc, set in local/aat_local.m): a participant
% newly included in the final sample and an open FD value.
% Part 1: brain coverage - for every participant with both sessions: number of explicit-mask
%         voxels without data (NaN) in con_0001; voxels the level-2 analysis loses
%         (SPM drops a voxel if ANY image has no data there), with and without cfg.qcDoc.newSubject.
% Part 2: mean framewise displacement (fMRIPrep confounds) for cfg.qcDoc.fdSubjects.
% Part 3: the blinding-file row(s) of cfg.qcDoc.newSubject (all columns) and duplicate check.
% Output: <outDir>/qc_<date>.txt and <outDir>/coverage_level1.csv (local only: IDs)

clear; clc;
cfg = aat_config();
stamp = char(datetime('now', 'Format', 'yyyy-MM-dd_HHmm'));
diary(fullfile(cfg.outDir, ['qc_' stamp '.txt']));

%% Part 1: coverage
fprintf('===== Part 1: brain coverage (con_0001 inside the explicit mask) =====\n');
try
    Vm = spm_vol(cfg.maskFile);
    M  = spm_read_vols(Vm) > 0;
    both = intersect(completeSubjects(fullfile(cfg.l1base, 'ses-1')), ...
                     completeSubjects(fullfile(cfg.l1base, 'ses-2')));
    fprintf('Participants with both sessions: %d\n', numel(both));
    rows = {}; missMaps = struct();
    for i = 1:numel(both)
        for s = 1:2
            f = fullfile(cfg.l1base, sprintf('ses-%d', s), both{i}, 'con_0001.nii');
            Y = spm_read_vols(spm_vol(f));
            miss = M & ~isfinite(Y);
            rows(end+1, :) = {both{i}, s, nnz(miss), 100 * nnz(miss) / nnz(M)}; %#ok<SAGROW>
            key = matlab.lang.makeValidName(sprintf('%s_%d', both{i}, s));
            missMaps.(key) = find(miss);
        end
    end
    Tc = cell2table(rows, 'VariableNames', {'sub', 'ses', 'nMissing', 'pctMissing'});
    writetable(Tc, fullfile(cfg.outDir, 'coverage_level1.csv'));

    % voxels lost in level 2 for each sample variant
    sets = {'N108 (final sample)', cfg.variant.N108.exclude; ...
            'N108 without cfg.qcDoc.newSubject', [cfg.variant.N108.exclude, {cfg.qcDoc.newSubject}]};
    for v = 1:2
        subs = setdiff(both, sets{v, 2});
        lost = false(size(M));
        for i = 1:numel(subs)
            for s = 1:2
                lost(missMaps.(matlab.lang.makeValidName(sprintf('%s_%d', subs{i}, s)))) = true;
            end
        end
        fprintf('%s (%d participants): level-2 mask loses %d of %d mask voxels (%.2f %%)\n', ...
            sets{v, 1}, numel(subs), nnz(lost), nnz(M), 100 * nnz(lost) / nnz(M));
    end

    keep = ~ismember(Tc.sub, [cfg.variant.N108.exclude, {cfg.qcDoc.newSubject}]);
    sv = sort(Tc.nMissing(keep));
    fprintf('\nMissing voxels per image, N108 sample: median %d, 95th percentile %d, max %d\n', ...
        round(median(sv)), sv(ceil(0.95 * numel(sv))), max(sv));
    for sub = {cfg.qcDoc.newSubject, cfg.qcDoc.compareSubject}
        r = Tc(strcmp(Tc.sub, sub{1}), :);
        for j = 1:height(r)
            rk = sum(Tc.nMissing(keep) > r.nMissing(j));
            fprintf('  %s ses-%d: %d missing (%.2f %%) - %d images of the N108 sample have more\n', ...
                sub{1}, r.ses(j), r.nMissing(j), r.pctMissing(j), rk);
        end
    end
    [~, ord] = sort(Tc.nMissing, 'descend');
    fprintf('\n10 images with the most missing voxels:\n');
    disp(Tc(ord(1:min(10, height(Tc))), :));
catch ME
    fprintf('Part 1 failed: %s\n', ME.message);
end

%% Part 2: mean FD from the fMRIPrep confounds
fprintf('\n===== Part 2: mean framewise displacement =====\n');
for sub = cfg.qcDoc.fdSubjects
    for s = 1:2
        try
            spmFile = fullfile(cfg.l1base, sprintf('ses-%d', s), sub{1}, 'SPM.mat');
            S = load(spmFile, 'SPM');
            p1 = strtrim(S.SPM.xY.P(1, :));
            p1 = regexprep(p1, ',\d+$', '');
            k = strfind(p1, 'RDoCStudy');
            if ~isempty(k), p1 = fullfile(cfg.serverRoot, p1(k(1):end)); end
            cand = {fileparts(p1)};
            if ~isempty(cfg.fmriprepDir)
                cand{end+1} = fullfile(cfg.fmriprepDir, sub{1}, sprintf('ses-%d', s), 'func'); %#ok<SAGROW>
            end
            tsv = '';
            for c = 1:numel(cand)
                dd = dir(fullfile(cand{c}, '*confounds*.tsv'));
                names = {dd.name};
                hit = names(contains(lower(names), 'aat'));
                if isempty(hit) && numel(names) == 1, hit = names; end
                if ~isempty(hit), tsv = fullfile(cand{c}, hit{1}); break; end
            end
            if isempty(tsv)
                fprintf('%s ses-%d: no confounds file found. First-level input image:\n   %s\n', sub{1}, s, p1);
                fprintf('   -> set cfg.fmriprepDir in aat_config.m and run again.\n');
                continue
            end
            T = readtable(tsv, 'FileType', 'text', 'Delimiter', '\t', 'TreatAsMissing', 'n/a');
            fd = T.framewise_displacement;
            fprintf('%s ses-%d: mean FD = %.3f mm (%d volumes, max %.2f mm) - %s\n', sub{1}, s, ...
                mean(fd(2:end), 'omitnan'), numel(fd), max(fd), tsv);
        catch ME
            fprintf('%s ses-%d: FD not computed (%s)\n', sub{1}, s, ME.message);
        end
    end
end
fprintf('Criterion: mean FD > 0.5 mm in either session -> exclusion.\n');

%% Part 3: blinding row of cfg.qcDoc.newSubject
fprintf('\n===== Part 3: blinding file, %s patno %d =====\n', cfg.qcDoc.blindingCentre, cfg.qcDoc.blindingPatno);
try
    B = readtable(cfg.blindingFile, 'TextType', 'char');
    isRow = strcmpi(strtrim(string(B.centre)), cfg.qcDoc.blindingCentre) & str2double(string(B.patno)) == cfg.qcDoc.blindingPatno;
    disp(B(isRow, :));
    fprintf('Rows found: %d (must be 1)\n', nnz(isRow));
catch ME
    fprintf('Part 3 failed: %s\n', ME.message);
end
diary off

%% ------------------------------------------------------------------------
function subs = completeSubjects(sesdir)
d = dir(sesdir);
names = {d([d.isdir]).name};
names = names(startsWith(names, 'sub-'));
ok = false(size(names));
for i = 1:numel(names)
    ok(i) = exist(fullfile(sesdir, names{i}, 'SPM.mat'), 'file') && ...
            exist(fullfile(sesdir, names{i}, 'con_0012.nii'), 'file');
end
subs = names(ok);
end
