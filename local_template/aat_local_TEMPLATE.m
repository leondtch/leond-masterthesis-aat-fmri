function L = aat_local()
% TEMPLATE - copy to local/aat_local.m (repository root) and fill in.
% The folder local/ is git-ignored: participant codes and paths never go to GitHub.
% The participant codes needed here are listed in Appendix A of the thesis.
L.serverRoot = '/path/to/server';       % folder that contains RDoCStudy
L.driveRoot  = '/path/to/drive';        % folder with DATA/ (BlindingORG.xlsx, site_list.csv, mask/)
L.qcExclude  = {'sub-00000'};           % QC exclusions (mean FD > 0.5 mm; insufficient coverage)
L.mustInclude = {};                     % optional: participants that must be in the final sample
% participants documented in 02_second_level/a04_qc_coverage_fd.m
L.qcDoc.newSubject     = 'sub-00000';
L.qcDoc.compareSubject = 'sub-00000';
L.qcDoc.fdSubjects     = {'sub-00000'};
L.qcDoc.blindingCentre = 'Berlin';
L.qcDoc.blindingPatno  = 0;
% first-level participant lists (01_first_level)
L.level1.ses1 = {'sub-00000'};
L.level1.ses2 = {'sub-00000'};
end
