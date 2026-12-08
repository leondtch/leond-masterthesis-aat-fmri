%% a03_make_explicit_mask.m
% Explicit whole-brain mask for the level-2 models (same approach as the ancillary-study team):
% TemplateFlow MNI152NLin6Asym brain mask (desc-brain, res-02), resampled to the grid of the
% contrast images (nearest neighbour), binarized at 0.5.
% - If the resampled mask is on the drive (cfg.maskOnDrive), it is copied to cfg.maskFile.
% - Otherwise cfg.maskFile is created from the TemplateFlow file cfg.tplMask (.nii.gz or .nii).
% - In both cases it is checked against the con grid.

clear; clc;
cfg = aat_config();

% reference: con_0001 of the first participant in ses-1
d = dir(fullfile(cfg.l1base, 'ses-1', 'sub-*', 'con_0001.nii'));
if isempty(d), error('No con_0001.nii found in %s', fullfile(cfg.l1base, 'ses-1')); end
refCon = fullfile(d(1).folder, d(1).name);
Vc = spm_vol(refCon);

outDir = fileparts(cfg.maskFile);
if ~exist(outDir, 'dir'), mkdir(outDir); end
if ~exist(cfg.maskFile, 'file') && exist(cfg.maskOnDrive, 'file')
    copyfile(cfg.maskOnDrive, cfg.maskFile);
    fprintf('Mask copied from the drive: %s\n', cfg.maskOnDrive);
end
if ~exist(cfg.maskFile, 'file')
    if ~exist(cfg.tplMask, 'file')
        error(['Neither the resampled mask nor the TemplateFlow file was found:\n  %s\n  %s\n' ...
               'Get tpl-MNI152NLin6Asym_res-02_desc-brain_mask.nii.gz (TemplateFlow) and put it there.'], ...
               cfg.maskOnDrive, cfg.tplMask);
    end
    % work on a copy in the results folder (the drive is read-only)
    if endsWith(cfg.tplMask, '.gz')
        tpl = char(gunzip(cfg.tplMask, outDir));                 % SPM cannot read .nii.gz
    else
        [~, n, e] = fileparts(cfg.tplMask);
        tpl = fullfile(outDir, [n e]); copyfile(cfg.tplMask, tpl);
    end

    flags = struct('interp', 0, 'mask', 0, 'mean', 0, 'which', 1, 'wrap', [0 0 0], 'prefix', 'r');
    spm_reslice({refCon; tpl}, flags);
    [p, n, e] = fileparts(tpl);
    Vr = spm_vol(fullfile(p, ['r' n e]));
    Y  = spm_read_vols(Vr) > 0.5;

    Vout = Vr;
    Vout.fname   = cfg.maskFile;
    Vout.dt      = [spm_type('uint8') 0];
    Vout.pinfo   = [1 0 0]';
    Vout.descrip = 'TemplateFlow MNI152NLin6Asym desc-brain mask, res-02, NN-resampled to con grid';
    spm_write_vol(Vout, uint8(Y));
    fprintf('Mask written: %s\n', cfg.maskFile);
else
    fprintf('Mask exists: %s\n', cfg.maskFile);
end

% checks: same grid as the con images? number of in-mask voxels?
Vm = spm_vol(cfg.maskFile);
Ym = spm_read_vols(Vm) > 0;
sameGrid = isequal(Vc.dim, Vm.dim) && max(abs(Vc.mat(:) - Vm.mat(:))) < 1e-4;
fprintf('Grid identical to con images: %d (mask %s, con %s)\n', sameGrid, mat2str(Vm.dim), mat2str(Vc.dim));
fprintf('In-mask voxels: %d (= %.0f ml)\n', nnz(Ym), nnz(Ym) * abs(det(Vm.mat(1:3, 1:3))) / 1000);
if ~sameGrid
    error('Mask grid differs from the con images - delete the mask file and run this script again.');
end
