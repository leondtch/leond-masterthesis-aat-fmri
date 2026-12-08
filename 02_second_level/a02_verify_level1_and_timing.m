%% a02_verify_level1_and_timing.m
% Part 1: checks that con_0001-0006 mean the same thing in every first-level model
%         (12 contrasts, regressors Happy/Neutral/Angry/Response, names and weights of con 1-6).
% Part 2: AAT timing from the same SPM.mat files (onset-to-onset intervals of the face trials,
%         inter-trial intervals if durations > 0) -> jitter range for the Methods.
% Reads only SPM.mat files (all participants except the QC exclusions).
% Output: <outDir>/level1_check_<date>.txt, <outDir>/aat_timing_per_session.csv (local only: IDs)

clear; clc;
cfg = aat_config();
stamp = char(datetime('now', 'Format', 'yyyy-MM-dd_HHmm'));
diary(fullfile(cfg.outDir, ['level1_check_' stamp '.txt']));

problems = {}; nChecked = 0;
rows = {};   % timing per session
for ses = {'ses-1', 'ses-2'}
    d = dir(fullfile(cfg.l1base, ses{1}, 'sub-*'));
    subs = setdiff({d([d.isdir]).name}, cfg.qcExclude);
    for i = 1:numel(subs)
        spmFile = fullfile(cfg.l1base, ses{1}, subs{i}, 'SPM.mat');
        if ~exist(spmFile, 'file'), continue; end
        S = load(spmFile, 'SPM'); SPM = S.SPM;

        % ---------- Part 1: contrasts ----------
        try
            if numel(SPM.xCon) ~= 12
                problems{end+1} = sprintf('%s %s: %d contrasts instead of 12', subs{i}, ses{1}, numel(SPM.xCon)); %#ok<SAGROW>
            end
            regNames = SPM.xX.name(1:4);
            if ~contains(regNames{1}, 'Happy') || ~contains(regNames{2}, 'Neutral') || ...
               ~contains(regNames{3}, 'Angry') || ~contains(regNames{4}, 'Response')
                problems{end+1} = sprintf('%s %s: regressor order %s', subs{i}, ses{1}, strjoin(regNames, ', ')); %#ok<SAGROW>
            end
            for c = 1:6
                w = SPM.xCon(c).c(1:4)';
                if ~strcmp(SPM.xCon(c).name, cfg.expectedL1Names{c}) || ~isequal(w, cfg.expectedL1Weights(c, :))
                    problems{end+1} = sprintf('%s %s: con_%04d is "%s" %s', subs{i}, ses{1}, c, ...
                                              SPM.xCon(c).name, mat2str(w)); %#ok<SAGROW>
                end
            end
            nChecked = nChecked + 1;
        catch ME
            problems{end+1} = sprintf('%s %s: could not check (%s)', subs{i}, ses{1}, ME.message); %#ok<SAGROW>
        end

        % ---------- Part 2: timing ----------
        try
            RT = SPM.xY.RT;
            toSec = 1; if strcmpi(SPM.xBF.UNITS, 'scans'), toSec = RT; end
            ons = []; dur = [];
            for u = 1:3                                   % Happy, Neutral, Angry
                o = SPM.Sess(1).U(u).ons(:) * toSec;
                dd = SPM.Sess(1).U(u).dur(:) * toSec;
                if numel(dd) == 1, dd = repmat(dd, size(o)); end
                ons = [ons; o]; dur = [dur; dd]; %#ok<AGROW>
            end
            [ons, ix] = sort(ons); dur = dur(ix);
            soa = diff(ons);
            iti = ons(2:end) - (ons(1:end-1) + dur(1:end-1));
            rows(end+1, :) = {subs{i}, ses{1}, numel(ons), RT, size(SPM.xX.X, 1), ...
                min(soa), median(soa), max(soa), min(dur), max(dur), min(iti), median(iti), max(iti)}; %#ok<SAGROW>
        catch ME
            fprintf('Timing not readable for %s %s: %s\n', subs{i}, ses{1}, ME.message);
        end
    end
end

fprintf('\n===== Part 1: first-level contrasts =====\n');
fprintf('Checked %d first-level models (participant x session).\n', nChecked);
if isempty(problems)
    fprintf('OK: con_0001-0006 = hap, neu, ang, hap>neu, ang>neu, hap>ang in all models.\n');
else
    fprintf('PROBLEMS FOUND (%d):\n', numel(problems));
    fprintf('  %s\n', problems{:});
end

fprintf('\n===== Part 2: AAT timing (face trials, seconds) =====\n');
if ~isempty(rows)
    Tt = cell2table(rows, 'VariableNames', {'sub', 'ses', 'nTrials', 'TR', 'nScans', ...
        'SOA_min', 'SOA_median', 'SOA_max', 'dur_min', 'dur_max', 'ITI_min', 'ITI_median', 'ITI_max'});
    writetable(Tt, fullfile(cfg.outDir, 'aat_timing_per_session.csv'));
    fprintf('Sessions: %d | TR: %s s | scans per run: %s\n', height(Tt), ...
        mat2str(unique(Tt.TR)'), mat2str(unique(Tt.nScans)'));
    fprintf('Face trials per run: min %d, max %d\n', min(Tt.nTrials), max(Tt.nTrials));
    fprintf('Onset-to-onset interval: min %.2f, median %.2f, max %.2f\n', ...
        min(Tt.SOA_min), median(Tt.SOA_median), max(Tt.SOA_max));
    fprintf('Modelled event duration: min %.2f, max %.2f\n', min(Tt.dur_min), max(Tt.dur_max));
    fprintf('Inter-trial interval (offset to next onset): min %.2f, median %.2f, max %.2f\n', ...
        min(Tt.ITI_min), median(Tt.ITI_median), max(Tt.ITI_max));
    fprintf('(If durations are 0, ITI = onset-to-onset interval.)\n');
end
diary off
