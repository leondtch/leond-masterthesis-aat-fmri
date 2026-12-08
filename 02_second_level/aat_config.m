function cfg = aat_config()
% aat_config.m - ALL paths and sample definitions for the scripts in this folder.
% Local values (paths, QC exclusions) come from local/aat_local.m, which is not part of the
% repository (see README). All other scripts call cfg = aat_config();
% Leon Dieterich, MSc thesis, December 2026

%% 1. LOCAL PATHS (from local/aat_local.m) ---------------------------------------------
localDir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'local');
if ~exist(fullfile(localDir, 'aat_local.m'), 'file')
    error('aat_config: %s not found -> copy local_template/aat_local_TEMPLATE.m to local/aat_local.m and fill it in.', fullfile(localDir, 'aat_local.m'));
end
addpath(localDir);
L = aat_local();

% Institute server (folder that CONTAINS 'RDoCStudy')
cfg.serverRoot = L.serverRoot;

% USB stick (exFAT, MOUNTPOINT column of lsblk, e.g. /media/<user>/AATSTICK).
% Inputs are read from its DATA folder: BlindingORG.xlsx, site_list.csv, mask.
cfg.driveRoot  = L.driveRoot;

% Group allocation: read directly from the drive, never copied to this computer
cfg.blindingFile = fullfile(cfg.driveRoot, 'DATA', 'BlindingORG.xlsx');

% Scanning site per participant (sub, site). Only checked for existence below; the final
% run_level2.m reads the site per session from the BIDS sidecars (DeviceSerialNumber).
cfg.siteFile = fullfile(cfg.driveRoot, 'DATA', 'site_list.csv');

% Explicit mask on the drive: either the already resampled mask OR the TemplateFlow file
% (a03_make_explicit_mask.m copies or creates the mask in the results folder)
cfg.maskOnDrive = fullfile(cfg.driveRoot, 'DATA', 'mask', 'mask_MNI152NLin6Asym_brain_res-02_conGrid.nii');
cfg.tplMask     = fullfile(cfg.driveRoot, 'DATA', 'mask', 'tpl-MNI152NLin6Asym_res-02_desc-brain_mask.nii.gz');

% Where results are WRITTEN. Empty = on the server, in the RFX folder (preferred).
% Only if the server is not writable: e.g.  cfg.writeRoot = fullfile(getenv('HOME'), 'AAT_tmp');
cfg.writeRoot = '';

% Optional: fMRIPrep derivatives folder (contains sub-*/ses-*/func/*confounds*.tsv).
% Leave empty - a04 first looks next to the input images stored in the first-level SPM.mat.
cfg.fmriprepDir = '';

%% 2. DERIVED PATHS (normally no changes needed) --------------------------------------
cfg.aatRoot = fullfile(cfg.serverRoot, 'RDoCStudy', 'MRI', 'BIDS_Analyses', 'AAT');
cfg.l1base  = fullfile(cfg.aatRoot, 'Final_FFX_ICAaroma_noImpMask_AFTERCrop_4conditions');
if isempty(cfg.writeRoot)
    cfg.l2root = fullfile(cfg.aatRoot, 'RFX');                % level-2 models (server)
else
    cfg.l2root = cfg.writeRoot;
end
cfg.outDir   = fullfile(cfg.l2root, 'AAT_results_2026-12');    % tables, maps, CSVs, logs, mask
cfg.maskFile = fullfile(cfg.outDir, 'mask', 'mask_MNI152NLin6Asym_brain_res-02_conGrid.nii');

%% 3. FIRST-LEVEL CONTRASTS -------------------------------------------------------------
cfg.contrasts = {
    '01_Happy_gt_baseline',    1;
    '02_Neutral_gt_baseline',  2;
    '03_Angry_gt_baseline',    3;
    '04_Happy_gt_Neutral',     4;
    '05_Angry_gt_Neutral',     5;
    '06_Happy_gt_Angry',       6;
};
cfg.expectedL1Names   = {'hap', 'neu', 'ang', 'hap>neu', 'ang>neu', 'hap>ang'};
cfg.expectedL1Weights = [1 0 0 0; 0 1 0 0; 0 0 1 0; 1 -1 0 0; 0 -1 1 0; 1 0 -1 0];

%% 4. SAMPLE VARIANTS -------------------------------------------------------------------
cfg.qcExclude = L.qcExclude;          % mean FD > 0.5 mm (n = 4), insufficient brain coverage (n = 1)
cfg.expectedGroups = {'FASTER', 'SCOTT&EVA', 'TAU'};

% Final sample: all 113 participants with both sessions minus the 5 QC exclusions
% = N = 108 (FASTER 31 / SCOTT&EVA 29 / TAU 48)
cfg.variant.N108.exclude     = cfg.qcExclude;
cfg.variant.N108.expectedN   = [31 29 48];
cfg.variant.N108.folder      = 'RFX_AAT_FullFactorial_N108_explicitMask';
cfg.variant.N108.mustInclude = L.mustInclude;
cfg.qcDoc = L.qcDoc;                  % participants documented in a04_qc_coverage_fd.m

%% 5. RESULTS THRESHOLDS ----------------------------------------------------------------
cfg.pVoxel   = 0.001;   % cluster-defining threshold (uncorrected)
cfg.kMin     = 50;      % minimum cluster size (voxels)
cfg.pCluster = 0.05;    % cluster-level FWE
cfg.sphereMM = 8;       % radius of the peak sphere for value extraction

%% 6. BASIC CHECKS ----------------------------------------------------------------------
if ~exist(fullfile(cfg.serverRoot, 'RDoCStudy'), 'dir')
    error('aat_config: no RDoCStudy folder in cfg.serverRoot = %s -> fix section 1.', cfg.serverRoot);
end
if ~exist(cfg.l1base, 'dir')
    error('aat_config: first-level folder not found: %s', cfg.l1base);
end
if ~exist(cfg.blindingFile, 'file')
    error('aat_config: blinding file not found: %s -> fix section 1.', cfg.blindingFile);
end
if ~exist(cfg.siteFile, 'file')
    error('aat_config: site list not found: %s -> fix section 1.', cfg.siteFile);
end
if ~exist(cfg.outDir, 'dir')
    [ok, msg] = mkdir(cfg.outDir);
    if ~ok
        error('aat_config: cannot create %s (%s) -> set cfg.writeRoot in section 1.', cfg.outDir, msg);
    end
end
end
