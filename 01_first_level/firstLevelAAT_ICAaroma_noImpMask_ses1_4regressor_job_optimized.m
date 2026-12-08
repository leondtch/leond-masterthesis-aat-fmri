%% First Level FFX Analysis for fMRI AAT Task Data
% Description: This script performs first level analyses on the ICA-AROMA data
% with implicit masking deactivated. It processes multiple subjects sequentially,
% specifying models, estimating parameters, and defining contrasts.
%
% Author: Original by Christian Kaufmann, adapted by Simon Kirsch, then by
% Muyu Lin. Further optimized 2025-02-26. Fixed 4-condition bug March 2026.
%
% Conditions: Happy (1), Neutral (2), Angry (3), Response (4 - no interest)
% Changelog:
%   - Fixed: Response was overwriting Angry at cond(3) - moved to cond(4)
%   - Fixed: contrast weights updated from 3 to 4 elements
%   - Fixed: data_ang variable renamed to data_resp for Response condition

%% Configuration Section

%% Local settings (folder local/ is not part of the repository, see README)
% local/aat_local.m defines the server root and the participant lists.
repoDir = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(repoDir, 'local'));
L = aat_local();
root = L.serverRoot;                 % folder that contains RDoCStudy
ffxSubjects = L.level1.ses1;

config = struct();
config.baseDirNifti = [root '/RDoCStudy/MRI/BIDS_Derivatives/fmriprep/fmriprep_output_pre_test/'];
config.subDirNifti = 'ses-1/func/';
config.niftiNameEndingWOZip = '_ses-1_task-AAT_space-MNI152NLin6Asym_desc-smoothAROMAnonaggr_bold.nii';
config.resultsBaseDirName = [root '/RDoCStudy/MRI/BIDS_Analyses/AAT/Final_FFX_ICAaroma_noImpMask_AFTERCrop_4conditions/ses-1/'];
config.designparameterDir = [root '/RDoCStudy/MRI/BIDS_Analyses/AAT/DesignParameter/SPM_Files_AAT8_crop/'];
config.SPMmatFile = '/SPM.mat';
config.TR = 0.8;
config.microtime = 72;
config.microtime0 = 36;
config.hpf = 128;

scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir)
    scriptDir = pwd;
end
config.errorLogFile = fullfile(scriptDir, 'error_log.txt');
config.progressLogFile = fullfile(scriptDir, 'progress_log.txt');

%% Initialize processing

totalStartTime = tic;
totalSubjects = length(ffxSubjects);
processingTimes = zeros(totalSubjects, 1);

fid = fopen(config.errorLogFile, 'a');
fprintf(fid, '=== Processing started at %s ===\n', datestr(now));
fclose(fid);

fid = fopen(config.progressLogFile, 'a');
fprintf(fid, '=== Processing started at %s ===\n', datestr(now));
fprintf(fid, 'Total subjects to process: %d\n', totalSubjects);
fclose(fid);

spm('defaults','FMRI');
spm_get_defaults('cmdline', true);
fprintf('Starting processing of %d subjects\n', totalSubjects);

%% Main processing loop

for noOfSubj = 1:totalSubjects
    subjectID = ffxSubjects{noOfSubj};

    if exist('matlabbatch', 'var')
        clear matlabbatch;
    end
    if exist('SPM', 'var')
        clear SPM;
    end

    fprintf('\nProcessing subject %d/%d: %s\n', noOfSubj, totalSubjects, subjectID);
    sumFFXEstimationDurationTemp = tic;

    try
        dataPath = [config.baseDirNifti, subjectID, filesep, config.subDirNifti];
        boldFile = [dataPath, subjectID, config.niftiNameEndingWOZip];

        if ~exist(boldFile, 'file')
            error('BOLD data not found: %s', boldFile);
        end

        designFiles = {'Happy', 'Neutral', 'Angry', 'Response'};
        for i = 1:length(designFiles)
            designFile = [config.designparameterDir, designFiles{i}, '_', subjectID, '_ses-1.txt'];
            if ~exist(designFile, 'file')
                error('Design file not found: %s', designFile);
            end
        end

        resultDir = [config.resultsBaseDirName, subjectID];
        if ~exist(resultDir, 'dir')
            mkdir(resultDir);
            fprintf('Created results directory: %s\n', resultDir);
        end

        dataPathResultsDir = {resultDir};
        SPMmatFileWithDataPath = {[resultDir, config.SPMmatFile]};

        matlabbatch{1}.spm.stats.fmri_spec.dir = dataPathResultsDir;
        matlabbatch{1}.spm.stats.fmri_spec.timing.units = 'secs';
        matlabbatch{1}.spm.stats.fmri_spec.timing.RT = config.TR;
        matlabbatch{1}.spm.stats.fmri_spec.timing.fmri_t = config.microtime;
        matlabbatch{1}.spm.stats.fmri_spec.timing.fmri_t0 = config.microtime0;

        matlabbatch{1}.spm.stats.fmri_spec.sess.scans = cellstr(spm_select('expand', boldFile));
        fprintf('Loaded %d scans\n', length(matlabbatch{1}.spm.stats.fmri_spec.sess.scans));

        fprintf('Loading design parameters...\n');

        % Happy condition - cond(1)
        data_hap = load([config.designparameterDir, 'Happy_', subjectID, '_ses-1.txt']);
        matlabbatch{1}.spm.stats.fmri_spec.sess.cond(1).name = 'Happy';
        matlabbatch{1}.spm.stats.fmri_spec.sess.cond(1).onset = data_hap(:,1);
        matlabbatch{1}.spm.stats.fmri_spec.sess.cond(1).duration = data_hap(:,2);
        matlabbatch{1}.spm.stats.fmri_spec.sess.cond(1).tmod = 0;
        matlabbatch{1}.spm.stats.fmri_spec.sess.cond(1).pmod = struct('name', {}, 'param', {}, 'poly', {});
        matlabbatch{1}.spm.stats.fmri_spec.sess.cond(1).orth = 1;

        % Neutral condition - cond(2)
        data_neu = load([config.designparameterDir, 'Neutral_', subjectID, '_ses-1.txt']);
        matlabbatch{1}.spm.stats.fmri_spec.sess.cond(2).name = 'Neutral';
        matlabbatch{1}.spm.stats.fmri_spec.sess.cond(2).onset = data_neu(:,1);
        matlabbatch{1}.spm.stats.fmri_spec.sess.cond(2).duration = data_neu(:,2);
        matlabbatch{1}.spm.stats.fmri_spec.sess.cond(2).tmod = 0;
        matlabbatch{1}.spm.stats.fmri_spec.sess.cond(2).pmod = struct('name', {}, 'param', {}, 'poly', {});
        matlabbatch{1}.spm.stats.fmri_spec.sess.cond(2).orth = 1;

        % Angry condition - cond(3)
        data_ang = load([config.designparameterDir, 'Angry_', subjectID, '_ses-1.txt']);
        matlabbatch{1}.spm.stats.fmri_spec.sess.cond(3).name = 'Angry';
        matlabbatch{1}.spm.stats.fmri_spec.sess.cond(3).onset = data_ang(:,1);
        matlabbatch{1}.spm.stats.fmri_spec.sess.cond(3).duration = data_ang(:,2);
        matlabbatch{1}.spm.stats.fmri_spec.sess.cond(3).tmod = 0;
        matlabbatch{1}.spm.stats.fmri_spec.sess.cond(3).pmod = struct('name', {}, 'param', {}, 'poly', {});
        matlabbatch{1}.spm.stats.fmri_spec.sess.cond(3).orth = 1;

        % Response condition - cond(4) - regressor of no interest
        data_resp = load([config.designparameterDir, 'Response_', subjectID, '_ses-1.txt']);
        matlabbatch{1}.spm.stats.fmri_spec.sess.cond(4).name = 'Response';
        matlabbatch{1}.spm.stats.fmri_spec.sess.cond(4).onset = data_resp(:,1);
        matlabbatch{1}.spm.stats.fmri_spec.sess.cond(4).duration = data_resp(:,2);
        matlabbatch{1}.spm.stats.fmri_spec.sess.cond(4).tmod = 0;
        matlabbatch{1}.spm.stats.fmri_spec.sess.cond(4).pmod = struct('name', {}, 'param', {}, 'poly', {});
        matlabbatch{1}.spm.stats.fmri_spec.sess.cond(4).orth = 1;

        matlabbatch{1}.spm.stats.fmri_spec.sess.multi_reg = {''};
        matlabbatch{1}.spm.stats.fmri_spec.sess.hpf = config.hpf;
        matlabbatch{1}.spm.stats.fmri_spec.fact = struct('name', {}, 'levels', {});
        matlabbatch{1}.spm.stats.fmri_spec.bases.hrf.derivs = [0 0];
        matlabbatch{1}.spm.stats.fmri_spec.volt = 1;
        matlabbatch{1}.spm.stats.fmri_spec.global = 'None';
        matlabbatch{1}.spm.stats.fmri_spec.mthresh = -Inf;
        matlabbatch{1}.spm.stats.fmri_spec.mask = {''};
        matlabbatch{1}.spm.stats.fmri_spec.cvi = 'AR(1)';

        matlabbatch{2}.spm.stats.fmri_est.spmmat = SPMmatFileWithDataPath;
        matlabbatch{2}.spm.stats.fmri_est.write_residuals = 0;
        matlabbatch{2}.spm.stats.fmri_est.method.Classical = 1;

        matlabbatch{3}.spm.stats.con.spmmat = SPMmatFileWithDataPath;

        % Contrast weights have 4 elements: [Happy Neutral Angry Response]
        % Response always gets weight 0 as it is a regressor of no interest
        contrasts = {
            {'hap',     [1  0  0  0]},
            {'neu',     [0  1  0  0]},
            {'ang',     [0  0  1  0]},
            {'hap>neu', [1 -1  0  0]},
            {'ang>neu', [0 -1  1  0]},
            {'hap>ang', [1  0 -1  0]},
            {'hap-',    [-1  0  0  0]},
            {'neu-',    [0  -1  0  0]},
            {'ang-',    [0   0 -1  0]},
            {'hap<neu', [-1  1  0  0]},
            {'ang<neu', [0   1 -1  0]},
            {'hap<ang', [-1  0  1  0]}
        };

        for i = 1:length(contrasts)
            matlabbatch{3}.spm.stats.con.consess{i}.tcon.name = contrasts{i}{1};
            matlabbatch{3}.spm.stats.con.consess{i}.tcon.weights = contrasts{i}{2};
            matlabbatch{3}.spm.stats.con.consess{i}.tcon.sessrep = 'none';
        end
        matlabbatch{3}.spm.stats.con.delete = 0;

        fprintf('Running SPM batch for subject %s...\n', subjectID);
        spm_get_defaults('cmdline', true);
        spm_jobman('run', matlabbatch);

        if ~exist([resultDir, config.SPMmatFile], 'file')
            warning('SPM.mat file not created for %s', subjectID);
        end

        sumFFXEstimationDuration = toc(sumFFXEstimationDurationTemp);
        processingTimes(noOfSubj) = sumFFXEstimationDuration;

        fprintf('Successfully processed %s in %0.1f minutes\n', subjectID, sumFFXEstimationDuration/60);

        fid = fopen(config.progressLogFile, 'a');
        fprintf(fid, 'Subject %s: SUCCESS - Processing time: %0.1f minutes\n', subjectID, sumFFXEstimationDuration/60);
        fclose(fid);

    catch ME
        errorMessage = sprintf('ERROR with subject %s: %s\n%s\n', subjectID, ME.message, getReport(ME, 'extended'));
        fprintf('\n%s\n', errorMessage);

        fid = fopen(config.errorLogFile, 'a');
        fprintf(fid, '\n%s\n', errorMessage);
        fclose(fid);

        fid = fopen(config.progressLogFile, 'a');
        fprintf(fid, 'Subject %s: FAILED - %s\n', subjectID, ME.message);
        fclose(fid);
    end

    fprintf('Progress: %d/%d subjects completed (%0.1f%%)\n', noOfSubj, totalSubjects, (noOfSubj/totalSubjects)*100);
end

%% Finalize

totalDuration = toc(totalStartTime);
successCount = sum(processingTimes > 0);
failCount = totalSubjects - successCount;
avgTime = mean(processingTimes(processingTimes > 0)) / 60;
totalTimeMin = totalDuration / 60;

fprintf('\n=== Processing Complete ===\n');
fprintf('Total subjects: %d\n', totalSubjects);
fprintf('Successfully processed: %d\n', successCount);
fprintf('Failed: %d\n', failCount);
fprintf('Average processing time per subject: %0.1f minutes\n', avgTime);
fprintf('Total processing time: %0.1f minutes (%0.1f hours)\n', totalTimeMin, totalTimeMin/60);

fid = fopen(config.progressLogFile, 'a');
fprintf(fid, '\n=== Processing completed at %s ===\n', datestr(now));
fprintf(fid, 'Successfully processed: %d\n', successCount);
fprintf(fid, 'Failed: %d\n', failCount);
fprintf(fid, 'Total processing time: %0.1f minutes\n', totalTimeMin);
fclose(fid);