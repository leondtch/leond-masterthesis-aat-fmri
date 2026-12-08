%% a01_log_versions.m
% Writes the software versions of this computer to <outDir>/versions_<date>.txt
% (needed for the Methods section). Takes a few seconds.

clear; clc;
cfg = aat_config();
stamp = char(datetime('now', 'Format', 'yyyy-MM-dd_HHmm'));
logFile = fullfile(cfg.outDir, ['versions_' stamp '.txt']);
diary(logFile);

fprintf('Date: %s\n', char(datetime('now')));
fprintf('MATLAB version: %s\n', version);
fprintf('MATLAB release: %s\n', version('-release'));
fprintf('Platform: %s\n', computer);
[~, os] = system('uname -a');      fprintf('OS: %s', os);
[~, host] = system('hostname');    fprintf('Host: %s', host);

spmPaths = which('spm', '-all');
if isempty(spmPaths)
    diary off
    error('SPM is not on the MATLAB path -> addpath(''/path/to/spm12'') and run again.');
end
fprintf('\nSPM installations on the MATLAB path (must be exactly 1):\n');
fprintf('  %s\n', spmPaths{:});
if numel(spmPaths) ~= 1
    warning('More than one (or no) SPM on the path - remove the others before running anything.');
end
[v, r] = spm('Ver');
fprintf('SPM: %s, release %s\n', v, r);
if ~strcmp(r, '7771')
    warning('SPM12 release is not 7771 - check before running level 2.');
end
fprintf('spm_spm.m revision: %s\n', spm('Ver', 'spm_spm'));

fprintf('\nFull ver output:\n');
ver
diary off
fprintf('\nWritten: %s\n', logFile);
