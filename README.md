# Frozen channels in the HBN-EEG releases

Code, specifications and derived results for:

> Prem Sagar and Ruban S. *Frozen channels are common in the Healthy Brain Network EEG releases and can bias average-referenced analyses.* Manuscript submitted to *Scientific Reports*.

The study scans every HBN-EEG resting-state recording in Releases 1–10 (2,597 recordings) for channels that hold one stored value for at least 1 s, measures what such channels do to an average reference and to the aperiodic exponent (Release 3, 181 children), tests whether PREP detects them, and audits how a convenience sample of HBN EEG analyses orders bad-channel detection and re-referencing.

**No EEG data are included.** All recordings are public: OpenNeuro ds005505–ds005515 (Releases 1–10) and the FCP-INDI mirror (`s3://fcp-indi/data/Projects/HBN/BIDS_EEG/`). The scripts download what they need.

## Repository layout

| Folder | Contents |
|---|---|
| `code/` | Every script, in one flat folder. Several scripts import others by name (`pilot_v31.py`, `wp1_census.py`), so keep them together and do not rename them. |
| `specs/` | Written specifications and amendments, each fixed before the analysis it governs was run. |
| `results/` | Derived tables reported in the paper (see below). |
| `figures/` | Figures 1–3 as PNG and PDF, plus `figure_numbers.json` with every number drawn. |

## How the scripts were run

All scripts were written as Google Colab cells with Google Drive mounted at `/content/drive`. Each one sets its paths at the top (`DRIVE = "/content/drive/MyDrive/hbn"`); change that line to run elsewhere, and put all of `code/` in that folder. Every run writes to a new time-stamped folder, refuses to overwrite earlier output, and stops if a reproduction gate fails. Exact package versions for each run are recorded in the provenance files the scripts write.

| Step | Script | Purpose | Paper |
|---|---|---|---|
| 0 | `setup_hbn_files.py` | Downloads and hash-checks three Release 3 pilot recordings | — |
| 1 | `pilot_v31.py` | Pipeline v3.1 (filtering, channel QC, average reference, Welch spectra, FOOOF 2–40 Hz). Importable module; run alone it processes the pilot | Methods |
| 2 | `run_r3_streaming.py` | Runs pipeline v3.1 on all Release 3 resting recordings, one child at a time | Methods |
| 3 | `analysis_r3_v31.py` | Pre-specified aperiodic analysis (plan fixed 20 Oct 2026; deviations D1, D2) | Suppl. Note 2 |
| 4 | `final_descriptives_cell.py` | Release 3 frozen-value types; attention coefficient intervals | Suppl. Table S1, Note 2 |
| 5 | `revision_P0_cell.py` | Decomposition of the fallback quantity, fit-range effects, exact stored values | Suppl. Table S2, Note 2 |
| 6 | `scan_stuck_channels.py` | Earlier 30-children-per-release scan; defines the 240-child cross-release sample | Gate G-C2; WP3 sample |
| 7 | `wp1_census.py` | Census of Releases 1–9 (gates G-C1, G-C2) | Results, Table 1 |
| 8 | `r10r11_diagnostic_cell.py` | Where Releases 10 and 11 can be read from (amendment A2, step 1) | Methods |
| 9 | `a2_r10r11_census.py` | Census of Releases 10 and 11 from OpenNeuro; combined summary (gates G-C3–G-C5) | Results, Table 1, Fig. 1 |
| 9b | `census_build_r10_tables.py` | Builds the Release 10 recording, channel and episode tables from the per-child results, using `wp1_census.py`'s own table code | Results tables |
| 10 | `wp2_harm.py` | Harm of frozen channels to the average reference, Release 3 (gate G-H1) | Results, Fig. 2, Suppl. Table S3 |
| 10b | `wp2b_harm.py` | Follow-up harm analysis (amendment A4): zero-channel dilution control, median and interpolate-then-average references, 2–40 Hz inflation, fixed-set exponent error, alpha power, freeze timing inside eyes-closed segments (gates G-H1–G-H3). Needs `pilot_v31.py`, `wp1_census.py`, `mne` | Results, Suppl. Table S7 |
| 10c | `wp2c_harm.py` | Harm controls (amendment A5, part 2): median reference over valid channels, repair of frozen samples, channel RMS outside freezes, common-signal size (gates G-H1, G-H3, G-H4) | Results, Suppl. Table S9 |
| 10d | `wp2c_diag.py` | WP2c diagnostic (A5): brief runs of the frozen value, repair of every frozen-value sample (gates G-H1, G-H5) | Results, Suppl. Table S9 |
| 11 | `wp2_checks_cell.py` | Read-only checks on WP2 outputs (outliers, failed fits) | Results |
| 12 | `detector_test_runner.py` | PREP detection on Release 3 | Results, Suppl. Table S4 |
| 13 | `wp3_detector_xrel.py` | PREP detection on the cross-release sample, by episode duration (gate G-P1) | Results, Fig. 3, Suppl. Table S4 |
| 14b | `wp3b_substitution.py` | PREP detection with every frozen-value sample replaced by an ordinary held value (A5, part 1; gate G-P2). Needs `wp3_detector_xrel.py` | Results, Suppl. Table S9 |
| 14 | `wp3_per_recording_cell.py` | Per-recording detection view (amendment A1) | Results, Suppl. Table S4 |
| 15 | `wp4_make_audit_tables.py` → `wp4_a3_update.py` → `wp4_spotcheck_update.py` → `wp4_a10_update.py` | Pipeline audit tables: round 1, round 2 (amendment A3), author spot-checks, then A10's verified classification and removal of the unretrievable A12. Run in that order in one folder; they reproduce `results/audit/` exactly | Results, Suppl. Table S5 |
| 16 | `make_figures_v4.py` | Figures from the saved result files | Figs 1–3 |
| 17 | `review2_exploratory.py` | Analyses added after the second external review (not pre-specified): exact median CIs, frozen-only age-slope contrast, worst-case values, dose–response, duration bands, detection criteria, threshold sensitivity, Cramér's V. Reads only `results/`; the age-slope part needs age and sex (`--harm`) | Results, Suppl. Tables S3, S4, S6 |

## Results files

| File | What it holds |
|---|---|
| `results/census/combined_summary.csv` | Per-release and total counts with Wilson 95% CIs, Releases 1–11, with the selection rule for each row |
| `results/census/census_recordings_*.csv` | One row per scanned recording (Releases 1–9: 2,118; Release 10: 479): duration, frozen-channel counts, whether the 193,893.78125 value occurs |
| `results/census/census_channels_*.csv` | One row per frozen channel: location (scalp or peripheral), episodes, longest and total frozen time, duration band, stored values |
| `results/census/census_episodes_*.csv` | One row per frozen episode: channel, start, duration, stored value |
| `results/census/selection_by_release.csv`, `frozen_by_status.csv` | Per release: participants listed, by resting-state status, and scanned; frozen-channel counts by curator status (Supplementary Table S8). Counts only; recomputed by `code/census_selection_counts.py` from the public participants files |
| `results/census/census_summary_R1-R9.csv`, `census_failures_R1-R9.csv` | Release 1–9 summary from `wp1_census.py`, and its scan failures (none) |
| `results/harm/harm_per_child.csv` | Per child: freeze group, exponent and reference amplitude under the correct, frozen-only and before-detection references, inflation and exponent error. Age and sex removed; they are in the HBN-EEG `participants.tsv` |
| `results/harm2b/` | Follow-up harm analysis (WP2b): per child, every reference condition and measure (`harm2b_per_child.csv`); freeze timing per frozen scalp channel, whole recording and eyes-closed segments (`harm2b_timing_per_channel.csv`); group summaries with exact CIs (`harm2b_summary.csv`); pre-stated readings (`harm2b_readings.json`); gates and package versions |
| `results/wp3b/` | PREP detection with every frozen-value sample replaced by an ordinary held value (A5 part 1): per channel, original and substituted flags and criteria; summary by duration band; readings |
| `results/harm2c/` | Harm controls (A5 part 2): per child, median reference over valid channels, repaired frozen samples, common-signal ratio and dilution prediction; per partly frozen channel, RMS outside freezes; group summaries with exact CIs; readings; gates and versions |
| `results/harm2c_diag/` | WP2c diagnostic (A5): per child, repair of every frozen-value sample; per channel, brief-run counts and RMS outside all frozen samples. The rail and far-from-median columns are reported in the paper as uninformative (valid channels exceed the same thresholds) |
| `results/detection/detector_xrel_per_channel.csv` | Every frozen channel in the cross-release sample, its duration band and whether PREP flagged it |
| `results/audit/` | Screening log (97 records), audit table (the 11 studies with retrievable methods; A12 remains only in the log) and the audit summary with its process notes |

Children with failed fits have empty exponent-error cells. Percentages in the paper use children with an estimable exponent as the denominator; `harm_summary.csv` from the original run used all children and is superseded on that point (Supplementary Table S3).

## Specifications

| File | Governs |
|---|---|
| `specs/revision_P0_spec.md` | `revision_P0_cell.py` |
| `specs/revision_B_spec.md` | WP1–WP4 |
| `specs/revision_B_amendments.md` | Amendments A1 and A2 |
| `specs/revision_B_A2_step2_spec_v2.md` | `a2_r10r11_census.py` |
| `specs/amendment_A3.md` | Second audit search round |
| `specs/revision_B_WP2b_spec.md` | `wp2b_harm.py` (amendment A4) |
| `specs/revision_B_A5_spec.md` | `wp3b_substitution.py`, `wp2c_harm.py`, `wp2c_diag.py` (amendment A5), with the clarifications made during testing |

## Requirements

Python 3 with numpy, scipy, pandas, matplotlib, statsmodels, requests and mne, plus the two pinned packages in `requirements.txt` (`fooof==1.1.1`, `pyprep==0.9.0`).

## Licence and citation

Code is released under the MIT licence (`LICENSE`). The derived tables describe public HBN-EEG data; use of the underlying recordings is governed by their own terms. Please cite the paper and the archived release of this repository (`CITATION.cff`).
