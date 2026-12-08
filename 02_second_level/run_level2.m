function run_level2(variantName, modelIdx)
% run_level2('N108', 1)      -> test run: model 01 only
% run_level2('N108', 2:6)    -> remaining models
%
% Second-level full factorial analysis, AAT task (final thesis version, December 2026).
% Based on RFX_FFX_ICAaroma_noImpMask_AFTERCrop_4conditions.m (Leon, March 2026) and
% RFX_AAT_FullFactorial_N108_explicitMask.m (November 2026).
%
% Design: 3 (Group: FASTER, SCOTT&EVA, TAU; independent, unequal variance) x
%         2 (Time: T0, T1; dependent, unequal variance) full factorial ANOVA, SPM12,
%         one model per first-level contrast (models 01-06).
% Sample: all participants with both sessions (n = 113) minus QC exclusions (mean FD > 0.5 mm:
%         n = 4; insufficient brain coverage: n = 1) = N = 108 (FASTER 31, SCOTT&EVA 29, TAU 48).
% Mask:   explicit TemplateFlow MNI152NLin6Asym brain mask resampled to the con grid.
% Covariate: scanning site per session (Berlin = 1, Freiburg = 0; from the DeviceSerialNumber in
%         the BIDS sidecars) interacting with Time (one column per time point, centred on the
%         overall mean), recommended by the supervisor.
% Contrast column order (checked at runtime):
%         [FASTER-PRE, FASTER-POST, SCOTT-PRE, SCOTT-POST, TAU-PRE, TAU-POST]

if nargin < 2, modelIdx = 1:6; end
cfg = aat_config();
V   = cfg.variant.(variantName);
l2base = fullfile(cfg.l2root, V.folder);
if ~exist(l2base, 'dir'), mkdir(l2base); end

stamp   = char(datetime('now', 'Format', 'yyyy-MM-dd_HHmm'));
logFile = fullfile(l2base, ['level2_log_' variantName '_' stamp '.txt']);
diary(logFile);
[sv, sr] = spm('Ver');
fprintf('Level-2 run %s started %s\n', variantName, char(datetime('now')));
fprintf('SPM: %s (release %s), spm_spm revision %s\nMATLAB: %s\nPlatform: %s\n\n', ...
        sv, sr, spm('Ver', 'spm_spm'), version, computer);
fprintf('Models: %s\nOutput: %s\n\n', mat2str(modelIdx), l2base);

if ~exist(cfg.maskFile, 'file')
    diary off; error('Explicit mask not found: %s -> run a03_make_explicit_mask.m first.', cfg.maskFile);
end

%% STEP 1 GROUP ASSIGNMENTS
T = readtable(cfg.blindingFile, 'TextType', 'char');
centreMap = containers.Map({'Berlin','Dresden','Essen','Freiburg','Mannheim','Tuebingen'}, ...
                           {'01','02','03','04','05','06'});
centre = toChar(T.centre);
patno  = str2double(string(T.patno));
grp    = toChar(T.group);
subID  = repmat({'unknown'}, height(T), 1);
for i = 1:height(T)
    if isKey(centreMap, centre{i}) && ~isnan(patno(i))
        subID{i} = ['sub-' centreMap(centre{i}) sprintf('%03d', patno(i))];
    end
end

%% STEP 2 PARTICIPANTS WITH BOTH SESSIONS COMPLETE
ses1dir = fullfile(cfg.l1base, 'ses-1');
ses2dir = fullfile(cfg.l1base, 'ses-2');
complete_both = intersect(completeSubjects(ses1dir), completeSubjects(ses2dir));
fprintf('Participants with both sessions complete: %d\n', numel(complete_both));

%% STEP 3 EXCLUSIONS AND GROUPS
notFound = setdiff(V.exclude, complete_both);
if ~isempty(notFound)
    fprintf('NOTE: excluded IDs not among complete participants: %s\n', strjoin(notFound, ', '));
end
included = setdiff(complete_both, V.exclude);
fprintf('Excluded: %d -> remaining: %d\n', numel(V.exclude) - numel(notFound), numel(included));

inBlind = ismember(subID, included);
dup = unique(subID(inBlind)); dupList = {};
for i = 1:numel(dup)
    if nnz(strcmp(subID, dup{i})) > 1, dupList{end+1} = dup{i}; end %#ok<AGROW>
end
if ~isempty(dupList)
    diary off; error('Participants listed more than once in the blinding file: %s', strjoin(dupList, ', '));
end
noGroup = setdiff(included, subID(inBlind));
if ~isempty(noGroup)
    fprintf('Without group assignment (NOT analysed): %s\n', strjoin(noGroup, ', '));
end

subs = subID(inBlind); gIn = grp(inBlind);
groupNames = unique(gIn);
fprintf('\nGroups found (alphabetical):\n');
for g = 1:numel(groupNames)
    fprintf('  grp%d = %s: N = %d\n', g, groupNames{g}, nnz(strcmp(gIn, groupNames{g})));
end
if ~isequal(groupNames(:)', cfg.expectedGroups)
    diary off; error('Groups are not exactly FASTER, SCOTT&EVA, TAU - contrasts would be wrong. Stopped.');
end
grp_subs = cell(1, 3);
for g = 1:3, grp_subs{g} = sort(subs(strcmp(gIn, groupNames{g}))); end
nGrp = cellfun(@numel, grp_subs);
fprintf('Group sizes: FASTER = %d, SCOTT&EVA = %d, TAU = %d (N = %d), expected %s\n', ...
        nGrp, sum(nGrp), mat2str(V.expectedN));
if ~isequal(nGrp, V.expectedN)
    diary off; error('Group sizes differ from the expected %s - nothing was run. Check the printout.', mat2str(V.expectedN));
end
for i = 1:numel(V.mustInclude)
    g = find(cellfun(@(x) ismember(V.mustInclude{i}, x), grp_subs));
    if isempty(g), diary off; error('%s is not in the sample.', V.mustInclude{i}); end
    fprintf('%s is included in group %s\n', V.mustInclude{i}, groupNames{g});
end
fprintf('\nIncluded participants:\n');
for g = 1:3, fprintf('  %s: %s\n', groupNames{g}, strjoin(grp_subs{g}, ' ')); end

%% STEP 3b SCANNING SITE PER SESSION (covariate: site x time, Dr. Lin 27.11.)
% Read from the BIDS sidecar of each AAT run (DeviceSerialNumber): two participants were
% scanned in Berlin at T0 and in Freiburg at T1, so the site is defined per session.
bidsDirs = {fullfile(cfg.serverRoot, 'RDoCStudy', 'MRI', 'BIDS_Data_Secured', 'BIDS_Data_Pre_Test_Cropped'), ...
            fullfile(cfg.serverRoot, 'RDoCStudy', 'MRI', 'BIDS_Data_Secured', 'BIDS_Data_Post_Test_Cropped')};
serialBerlin = '167074'; serialFreiburg = '66051';
allIn = vertcat(grp_subs{:});
siteOf = containers.Map(); bad = {}; rowsSite = {};
for i = 1:numel(allIn)
    for t = 1:2
        fdir = fullfile(bidsDirs{t}, allIn{i}, sprintf('ses-%d', t), 'func');
        dj = dir(fullfile(fdir, '*AAT*bold.json'));
        if isempty(dj), bad{end+1} = sprintf('%s ses-%d: no AAT json', allIn{i}, t); continue; end %#ok<AGROW>
        J = jsondecode(fileread(fullfile(fdir, dj(1).name)));
        if isfield(J, 'DeviceSerialNumber'), sn = strtrim(char(string(J.DeviceSerialNumber))); else, sn = ''; end
        if ismember(sn, {serialBerlin, '167072'}), v = 1; elseif strcmp(sn, serialFreiburg), v = 0;
        else, bad{end+1} = sprintf('%s ses-%d: serial "%s"', allIn{i}, t, sn); continue; end %#ok<AGROW>
        siteOf(sprintf('%s_%d', allIn{i}, t)) = v;
        rowsSite(end+1, :) = {allIn{i}, t, sn, v}; %#ok<AGROW>
    end
end
if ~isempty(bad)
    diary off; error('Scanning site not identifiable:\n  %s', strjoin(bad, '\n  '));
end
if ~exist(cfg.outDir, 'dir'), mkdir(cfg.outDir); end
writetable(cell2table(rowsSite, 'VariableNames', {'sub', 'ses', 'DeviceSerialNumber', 'Berlin'}), ...
           fullfile(cfg.outDir, 'scan_site_per_session.csv'));
fprintf('\nScanning site per session (Berlin / Freiburg), from DeviceSerialNumber:\n');
for g = 1:3
    for t = 1:2
        b = cellfun(@(x) siteOf(sprintf('%s_%d', x, t)), grp_subs{g});
        fprintf('  %s T%d: %d / %d\n', groupNames{g}, t - 1, sum(b), numel(b) - sum(b));
    end
end
sw = allIn(cellfun(@(x) siteOf([x '_1']) ~= siteOf([x '_2']), allIn));
fprintf('Site differs between T0 and T1: %s\n', strjoin(sw(:)', ', '));

%% STEP 4 FIRST-LEVEL CONTRAST CHECK (descriptions of the first participant)
fprintf('\nFirst-level contrast check (%s, ses-1):\n', grp_subs{1}{1});
for c = 1:size(cfg.contrasts, 1)
    Vc = spm_vol(fullfile(ses1dir, grp_subs{1}{1}, sprintf('con_%04d.nii', cfg.contrasts{c, 2})));
    fprintf('  %-26s con_%04d -> %s\n', cfg.contrasts{c, 1}, cfg.contrasts{c, 2}, Vc.descrip);
end

%% STEP 5 LEVEL 2 PER MODEL
spm('defaults', 'FMRI');
spm_get_defaults('cmdline', true);
spm_jobman('initcfg');
con = level2Contrasts();

for c = modelIdx
    conName   = cfg.contrasts{c, 1};
    conFile   = sprintf('con_%04d.nii', cfg.contrasts{c, 2});
    outputDir = fullfile(l2base, conName);
    fprintf('\n===== Model %d: %s (%s) =====\n', c, conName, conFile);
    if exist(fullfile(outputDir, 'SPM.mat'), 'file')
        oldDir = [outputDir '_old_' stamp];
        movefile(outputDir, oldDir);
        fprintf('Existing model moved to %s\n', oldDir);
    end
    if ~exist(outputDir, 'dir'), mkdir(outputDir); end

    scans = cell(3, 2); missing = {};
    for g = 1:3
        for s = 1:numel(grp_subs{g})
            f1 = fullfile(ses1dir, grp_subs{g}{s}, conFile);
            f2 = fullfile(ses2dir, grp_subs{g}{s}, conFile);
            if exist(f1, 'file') && exist(f2, 'file')
                scans{g, 1}{end+1, 1} = [f1 ',1'];
                scans{g, 2}{end+1, 1} = [f2 ',1'];
            else
                missing{end+1} = grp_subs{g}{s}; %#ok<AGROW>
            end
        end
    end
    if ~isempty(missing)
        fprintf('Missing %s for: %s -> model skipped\n', conFile, strjoin(missing, ', '));
        continue
    end

    clear matlabbatch
    fd.dir = {outputDir};
    fd.des.fd.fact(1) = struct('name', 'Group', 'levels', 3, 'dept', 0, 'variance', 1, 'gmsca', 0, 'ancova', 0);
    fd.des.fd.fact(2) = struct('name', 'Time',  'levels', 2, 'dept', 1, 'variance', 1, 'gmsca', 0, 'ancova', 0);
    k = 0;
    for g = 1:3
        for t = 1:2
            k = k + 1;
            fd.des.fd.icell(k).levels = [g t];
            fd.des.fd.icell(k).scans  = scans{g, t};
        end
    end
    fd.des.fd.contrasts = 0;                 % no automatic SPM contrasts
    % site covariate in the order of the scans (cells G1T1, G1T2, G2T1, ...; participants as above),
    % interacting with Time (iCFI = 3 -> one column per time point), centred on the overall mean
    siteVec = [];
    for g = 1:3
        for t = 1:2
            siteVec = [siteVec; cellfun(@(x) siteOf(sprintf('%s_%d', x, t)), grp_subs{g}(:))]; %#ok<AGROW>
        end
    end
    fd.cov = struct('c', siteVec, 'cname', 'Site', 'iCFI', 3, 'iCC', 1);
    fd.multi_cov = struct('files', {}, 'iCFI', {}, 'iCC', {});
    fd.masking.tm.tm_none = 1;
    fd.masking.im = 1;
    fd.masking.em = {[cfg.maskFile ',1']};    % explicit brain mask
    fd.globalc.g_omit = 1;
    fd.globalm.gmsca.gmsca_no = 1;
    fd.globalm.glonorm = 1;
    matlabbatch{1}.spm.stats.factorial_design = fd;

    matlabbatch{2}.spm.stats.fmri_est.spmmat = {fullfile(outputDir, 'SPM.mat')};
    matlabbatch{2}.spm.stats.fmri_est.write_residuals = 0;
    matlabbatch{2}.spm.stats.fmri_est.method.Classical = 1;

    % 1) specify only, then check columns and cell sizes BEFORE estimating
    spm_jobman('run', matlabbatch(1));
    S = load(fullfile(outputDir, 'SPM.mat'));
    colNames = S.SPM.xX.name;
    fprintf('Design columns: %s\n', strjoin(colNames, ' | '));
    expected = [1 1; 1 2; 2 1; 2 2; 3 1; 3 2];
    if numel(colNames) ~= 8
        diary off; error('Design has %d columns instead of 8 (6 cells + site x time). Stopped.', numel(colNames));
    end
    for k = 1:6
        lv = str2double(regexp(colNames{k}, '\d+', 'match'));
        if numel(lv) < 2 || ~isequal(lv(end-1:end), expected(k, :))
            diary off; error('Design column %d is "%s", expected Group %d, Time %d. Stopped.', ...
                             k, colNames{k}, expected(k, 1), expected(k, 2));
        end
    end
    nPerCell = sum(S.SPM.xX.X(:, 1:6) ~= 0);
    expCell  = reshape([V.expectedN; V.expectedN], 1, []);
    fprintf('Images per cell: %s (expected %s)\n', mat2str(nPerCell), mat2str(expCell));
    if ~isequal(nPerCell, expCell)
        diary off; error('Images per cell differ from the expected numbers. Stopped.');
    end

    sc = S.SPM.xX.X(:, 7:8);
    fprintf('Site columns: %s | non-zero entries %d and %d (expected %d each)\n', ...
            strjoin(colNames(7:8), ' | '), nnz(sc(:, 1)), nnz(sc(:, 2)), sum(V.expectedN));

    % contrasts: zero weights for the two site columns
    nCol = numel(colNames);
    matlabbatch{3}.spm.stats.con.spmmat = {fullfile(outputDir, 'SPM.mat')};
    matlabbatch{3}.spm.stats.con.delete = 1;
    for i = 1:size(con, 1)
        w = [con{i, 3}, zeros(size(con{i, 3}, 1), nCol - 6)];
        if con{i, 2} == 'F'
            matlabbatch{3}.spm.stats.con.consess{i}.fcon = struct('name', con{i, 1}, 'weights', w, 'sessrep', 'none');
        else
            matlabbatch{3}.spm.stats.con.consess{i}.tcon = struct('name', con{i, 1}, 'weights', w, 'sessrep', 'none');
        end
    end

    % 2) estimate and compute contrasts
    spm_jobman('run', matlabbatch(2:3));
    S = load(fullfile(outputDir, 'SPM.mat'));
    fprintf('Contrasts written: %d (expected %d)\n', numel(S.SPM.xCon), size(con, 1));
    fprintf('Completed: %s  (%s)\n', conName, char(datetime('now')));
end
fprintf('\nDone. Results: %s\nLog: %s\n', l2base, logFile);
diary off
end

%% ------------------------------------------------------------------------
function con = level2Contrasts()
% columns: [FASTER-PRE, FASTER-POST, SCOTT-PRE, SCOTT-POST, TAU-PRE, TAU-POST]
con = {
    'Main_effect_Group',                          'F', [1 1 -1 -1 0 0; 0 0 1 1 -1 -1];
    'Main_effect_Time',                           'F', [-1 1 -1 1 -1 1];
    'Interaction_Group_x_Time',                   'F', [1 -1 -1 1 0 0; 0 0 1 -1 -1 1];
    'POST_gt_PRE_allGroups',                      'T', [-1 1 -1 1 -1 1];
    'PRE_gt_POST_allGroups',                      'T', [1 -1 1 -1 1 -1];
    'FASTER_POST_gt_PRE',                         'T', [-1 1 0 0 0 0];
    'FASTER_PRE_gt_POST',                         'T', [1 -1 0 0 0 0];
    'SCOTT_POST_gt_PRE',                          'T', [0 0 -1 1 0 0];
    'SCOTT_PRE_gt_POST',                          'T', [0 0 1 -1 0 0];
    'TAU_POST_gt_PRE',                            'T', [0 0 0 0 -1 1];
    'TAU_PRE_gt_POST',                            'T', [0 0 0 0 1 -1];
    'FASTER_gt_SCOTT',                            'T', [1 1 -1 -1 0 0];
    'FASTER_lt_SCOTT',                            'T', [-1 -1 1 1 0 0];
    'FASTER_gt_TAU',                              'T', [1 1 0 0 -1 -1];
    'FASTER_lt_TAU',                              'T', [-1 -1 0 0 1 1];
    'SCOTT_gt_TAU',                               'T', [0 0 1 1 -1 -1];
    'SCOTT_lt_TAU',                               'T', [0 0 -1 -1 1 1];
    'FASTER_DIFF_gt_SCOTT_DIFF',                  'T', [-1 1 1 -1 0 0];
    'FASTER_DIFF_lt_SCOTT_DIFF',                  'T', [1 -1 -1 1 0 0];
    'FASTER_DIFF_gt_TAU_DIFF',                    'T', [-1 1 0 0 1 -1];
    'FASTER_DIFF_lt_TAU_DIFF',                    'T', [1 -1 0 0 -1 1];
    'SCOTT_DIFF_gt_TAU_DIFF',                     'T', [0 0 -1 1 1 -1];
    'SCOTT_DIFF_lt_TAU_DIFF',                     'T', [0 0 1 -1 -1 1];
    'EXPLORATORY_FASTERplusSCOTT_gt_TAU_change',  'T', [-1 1 -1 1 2 -2];
    'BASELINE_Group_T0',                          'F', [1 0 -1 0 0 0; 0 0 1 0 -1 0];
    'BASELINE_FASTER_PRE_gt_SCOTT_PRE',           'T', [1 0 -1 0 0 0];
    'BASELINE_FASTER_PRE_lt_SCOTT_PRE',           'T', [-1 0 1 0 0 0];
    'BASELINE_FASTER_PRE_gt_TAU_PRE',             'T', [1 0 0 0 -1 0];
    'BASELINE_FASTER_PRE_lt_TAU_PRE',             'T', [-1 0 0 0 1 0];
    'BASELINE_SCOTT_PRE_gt_TAU_PRE',              'T', [0 0 1 0 -1 0];
    'BASELINE_SCOTT_PRE_lt_TAU_PRE',              'T', [0 0 -1 0 1 0];
    'TASK_mean_allCells_positive',                'T', [1 1 1 1 1 1];
    'TASK_mean_allCells_negative',                'T', [-1 -1 -1 -1 -1 -1];
};
end

function c = toChar(x)
% table column (cell, char or string, possibly with missing values) -> trimmed cellstr
s = string(x);
s(ismissing(s)) = "";
c = cellstr(strtrim(s));
end

function subs = completeSubjects(sesdir)
% participants with SPM.mat and the last first-level contrast (con_0012) in a session folder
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
