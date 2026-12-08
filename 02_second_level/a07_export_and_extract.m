%% a07_export_and_extract.m
% Tables (all models, all contrasts), maps of the FWE-significant clusters, and the
% participant-level values from the Group x Time clusters (pre-post plot).
% Takes roughly 20-40 minutes. Output: <RFX folder>/AAT_results_2026-12/tables and /maps
clear; clc;
cfg = aat_config();
diary(fullfile(cfg.outDir, ['export_' char(datetime('now', 'Format', 'yyyy-MM-dd_HHmm')) '.txt']));
for v = {'N108'}
    try
        export_level2_results(v{1});
    catch ME
        fprintf('export %s failed: %s\n', v{1}, ME.message);
    end
    try
        extract_cluster_values(v{1});
    catch ME
        fprintf('extraction %s failed: %s\n', v{1}, ME.message);
    end
end
diary off
