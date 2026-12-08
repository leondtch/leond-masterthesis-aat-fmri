# AAT fMRI analysis – MSc thesis (FASTER / SCOTT&EVA ancillary study)

Analysis scripts for the MSc thesis (Psychology, Humboldt-Universität zu Berlin, 2026) on
pre–post changes in brain activation during an explicit approach–avoidance task (AAT) in autistic
adults who received FASTER, SCOTT&EVA, or treatment as usual (TAU).

The repository contains **code only**: no imaging data, no questionnaire data, no participant codes
and no local paths. Participant codes needed to reproduce the analyses are listed in Appendix A of
the thesis; data are available from the study team upon request.

## Structure

| Folder | Content | Thesis |
|---|---|---|
| `01_first_level/` | First-level GLMs per participant and session (SPM12) | Methods: First-Level Analysis |
| `02_second_level/` | Explicit mask, QC checks, 3 × 2 full-factorial models, result export (SPM12) | Methods: Second-Level Analysis; Tables 2–3, Appendix C1–C2 |
| `03_results/` | Cluster composition, results tables, SPM result-window exports, Figure 4 | Tables 2–3, Appendix C1–C3, Figure 4 |
| `04_baseline_exploratory/` | Baseline characteristics, exploratory IQ analysis | Table 1, Appendix B, exploratory analyses |
| `local_template/` | Templates for the local settings (fake codes) | – |

## Requirements

- MATLAB (first level: R2023b; second level: R2026a) with SPM12 (release 7771)
- Python 3.9 with pandas, NumPy, SciPy, matplotlib, nibabel (and openpyxl for `baseline_stats.py`)

## Setup

Create a folder `local/` in the repository root (it is git-ignored) and add:

1. `local/aat_local.m` – copy of `local_template/aat_local_TEMPLATE.m` with the server path, the
   QC exclusions and the first-level participant lists.
2. `local/final_sample_ids.txt` and `local/qc_exclusions.tsv` – see the templates
   (used by `baseline_stats.py`).

## Run order

1. **First level** (`01_first_level/`): run the ses-1 and ses-2 scripts in MATLAB.
2. **Second level** (`02_second_level/`, run from this folder in MATLAB):
   - `a01_log_versions` – software versions
   - `a02_verify_level1_and_timing` – checks first-level contrasts and task timing
   - `a03_make_explicit_mask` – TemplateFlow MNI152NLin6Asym brain mask on the contrast grid
   - `a04_qc_coverage_fd` – QC documentation (brain coverage, mean framewise displacement)
   - `a05_level2_test` – test run (model 01), then `a06_level2_rest` – models 02–06
     (both call `run_level2.m`; settings in `aat_config.m`)
   - `a07_export_and_extract` – peak tables, thresholded maps, cluster values
3. **Results** (`03_results/`):
   - `cluster_composition_all.m` – Neuromorphometrics composition of all clusters (set the two paths at the top)
   - `make_results_tables_v2.py` – LaTeX tables; run in the folder that contains `N108_peaks.csv`
     and `N108_cluster_composition_all.csv`
   - `export_spm_results_windows.m` – SPM Results-window exports for Appendix C3 (set the two paths at the top)
   - `plot_fig3.py` – Figure 4 (interaction maps and pre–post values). Needs the skull-stripped
     MNI ICBM152 2009a template next to the script, e.g. created with nilearn:
     `python3 -c "from nilearn import datasets; import nibabel as nib; nib.save(datasets.load_mni152_template(resolution=1), 'mni_icbm152_2009a_brain_1mm.nii.gz')"`
4. **Baseline and exploratory** (`04_baseline_exploratory/`):
   - `baseline_stats.py` – Table 1 and Appendix B
   - `iq_check.py` – exploratory analysis of verbal IQ and change in the main cluster

The cytoarchitectonic assignment of the main cluster was done in the GUI of the SPM Anatomy Toolbox v3.0.

## Notes

- The first-level scripts were originally written by Christian Kaufmann and adapted by Simon Kirsch
  and Muyu Lin; they were further modified for this thesis (the response regressor had overwritten the angry condition; four regressors with updated contrast weights).
- Parts of the code were written with the assistance of an AI tool (Claude, Anthropic); all scripts
  were run and checked by the author.
