# Amendment A5 specification: detection with an ordinary frozen value, and harm controls
# (third review, items 48, 52, 61 and Part 3)

**Status:** proposed, awaiting approval. No code exists yet.
**Written:** 2 November 2026, after the third review and after WP2b's results had been seen. Both parts are post hoc follow-ups and will be reported as such. What this document fixes in advance is how each part is computed and how each result will be read, before any A5 output exists.

---

## Part 1 (WP3b): would PREP still catch partial freezes at an ordinary value?

**Question.** Of the partial freezes PREP caught, those shorter than 30 s were all flagged by non-flat criteria (spectral, deviation, correlation). Did that depend on the extreme stored value (about ±194,000 or ±220,853)?

**Recordings.** The 96 recordings in the cross-release detector sample (Releases 1, 2 and 4–9) that contain at least one partially frozen channel (284 channels; 164 in 36 recordings have a longest freeze under 30 s).

**Substitution.** For every frozen episode on a partially frozen channel, replace the stored value by **the channel's last non-frozen sample before the episode** (the first one after it when the episode starts the recording): a hold-last-value freeze at the channel's own level, which is what a stuck converter would produce. Episodes are found with the census's own `runs_ge_1s()`. Channels frozen for the whole recording are left unchanged; every other sample is untouched.

**Detection.** pyprep 0.9.0 `NoisyChannels`, with exactly the WP3 configuration (default criteria, detrending, no line-noise removal), without RANSAC (it changed nothing in WP3). For each channel: flagged or not, and the criteria that flagged it.

**Gate G-P2.** Before any substituted run, the original (unsubstituted) data of the first 10 recordings are re-run; flags and criteria must reproduce WP3 exactly for every frozen channel, or the run stops.

**Readings fixed now** (per channel, by longest-episode band: under 30 s; 30 s or more):

| Change in the share flagged, original to substituted | Reading |
|---|---|
| Drop of 20 percentage points or more | Detection of that band depended on the extreme value |
| Drop of 5 points or less | Detection did not depend on the extreme value |
| In between | Partly dependent |

Also reported: which criteria flag substituted channels, and for the 36 recordings with freezes under 30 s, how many have every frozen channel flagged.

---

## Part 2 (WP2c): harm controls, Release 3

Same 181 children, pipeline v3.1 imported unchanged, gates G-H1–G-H3 as WP2b plus **G-H4**: `frozen_only` exponent and 1–110 Hz inflation reproduce WP2b within 10⁻⁶.

**(a) Does a median reference protect against frozen channels?** New condition `median_valid`: channel-wise median over the correct reference set. Compare `median` (all scalp + Cz, from WP2b) with `median_valid` for the same child; the difference isolates the frozen and other bad channels, holding the median reference's own effect constant.
*Reading:* the median reference **protects** if, in the partly frozen group, the median inflation of `median` relative to `median_valid` is below 1.1-fold and fewer than 10% of children differ by more than 0.05 in exponent; otherwise it does not.

**(b) Transients or a channel broken throughout?** New condition `repaired_added`: each partially frozen scalp channel has its frozen samples replaced, in the raw data, by spherical-spline interpolation from the valid channels (MNE, GSN-HydroCel-129 template), shifted to the channel's own median level so that no step is created; the repaired channels are then preprocessed as usual and added to the correct reference, exactly as in `frozen_only`.
*Reading:* if median inflation under `repaired_added` is below 1.1-fold while `frozen_only` exceeds 2-fold, the harm is attributed to the frozen segments and their boundaries; if `repaired_added` keeps at least half of `frozen_only`'s inflation on the log scale, the channels are reported as harmful beyond their freezes; anything between is reported as mixed.

**(c) Are partly frozen channels abnormal between freezes?** For each partially frozen scalp channel, RMS during the eyes-closed segments, excluding frozen samples and 2 s either side, under the correct reference, divided by the median RMS of the child's valid scalp channels. Reported as the median and range; no threshold.

**(d) How large is the common signal behind the 19.7-fold child?** For every child: the RMS of the correct reference signal (the common signal it removes) divided by the median RMS of valid scalp channels after correct referencing. For NDARJP444DZM, the dilution account predicts an inflation of about √(1 + (k/(N+k))² × ratio²), with k = 28 added channels and N the correct reference size; predicted and observed inflation are both reported, with the cohort distribution of the ratio.

---

## Outputs and execution

- New folders `revision_B/detector_xrel/wp3b_v1/` and `revision_B/harm/harm_v2c/`, resumable, never overwriting, each with a summary folder holding per-item CSVs, a readings JSON and gate provenance.
- Two Colab cells (`wp3b_substitution.py`, `wp2c_harm.py`), each importing the existing code unchanged. Expected runtime: Part 1 about 2–3 hours, Part 2 about 1.5 hours.
- Before you run either, I test both on synthetic recordings with known answers (planted freezes at extreme and ordinary values; a planted common signal), including deliberately failing every gate.
- Results replace the corresponding statements in the manuscript whatever they show.

---

## Clarifications made during synthetic testing (2 November 2026, before any real data were run)

1. **Part 2(c)** is measured on the *repaired* partly frozen channel, still excluding the frozen samples and 2 s either side. On the unrepaired channel, the filter tails of a ±194,000 µV step outlast the 2 s margin: synthetic channels that are normal outside their freezes then read 3.1 (up to 5.5) times the valid-channel RMS instead of about 1. With the repaired channel they read 1.05 (0.60–1.50).
2. **Part 1** replaces *every* sample equal to the channel's frozen value(s), including runs shorter than 1 s, not only the census episodes. Such runs are the same artefact; leaving them at the extreme value would bias the test towards "still detected". The number of samples replaced per channel is reported.

Approved specification (2 November 2026) otherwise unchanged.

---

## Addition: WP2c diagnostic (decided 23 November 2026, after WP2c's results had been seen)

**Why.** WP2c Part 2(b) repaired only the census episodes (identical value for at least 1 s). Repairing them did not reduce the harm, and Part 2(c) found partly frozen channels a median 28 times larger than valid channels outside those episodes. Brief runs (under 1 s) of the same frozen value, which the repair left in place, could explain both. WP3b already replaced every frozen-value sample; WP2c did not.

**What.** For the 55 Release 3 children with partly frozen scalp channels (script `wp2c_diag.py`): samples at the frozen value(s) outside the census episodes; a reference with every frozen-value sample repaired (same interpolation and level shift as WP2c); the RMS ratio of Part 2(c) excluding every frozen-value sample ±2 s; stored values beyond ±100,000 µV that are not at the frozen value (rail excursions); and the fraction of samples more than 1,000 µV from the channel's median, against valid scalp channels.

**Readings fixed before the run** (partly frozen group, median 1–110 Hz inflation): if repairing every frozen-value sample brings it below 1.1-fold while frozen-only exceeds 2-fold, the harm is attributed to the frozen values, including brief runs the census misses; if it keeps at least half of the frozen-only inflation on the log scale, the channels are reported as harmful beyond their frozen values; otherwise mixed. Counts are reported as they fall.

**Gate G-H5:** the frozen-only and ≥1 s-repaired inflation, and the correct-reference exponent, must reproduce WP2c within 10⁻⁶ for every child.

**Synthetic test** (one channel with two ≥1 s freezes, ten 0.2 s runs of the same value and one 0.5 s rail excursion): 1,000 brief-run samples and 250 rail samples recovered exactly; inflation 27.2-fold, 25.0 after the ≥1 s repair, 5.3 after repairing every frozen-value sample. G-H5 stops the run on a 0.1% mismatch.
