# Changelog

## 0.5.2 (proposed, 2026-12-26; not released)

Three changes the methods paper's runs called for, each reproduced on plain noise before it was built.

- `nullcoh`: inter-subject surrogates scale each subject's channels to unit variance before pooling (`'scale'`, default `'unit'` for `intersubject`, `'none'` keeps 0.5.1). Five subjects of unequal amplitude, independent noise, 600 records: 26.7% under p = 0.05 unscaled, 2.5% scaled. A channel constant within one subject is refused.
- `nullcoh`: new method `'truncshift'`, the truncated time-shift test (Harris 2020), with `'maxlag'` (default a quarter of the record). A 10.25 Hz rhythm with an 8 s amplitude correlation on three-window records: 8.0% (circular shift) and 19.5% (phase randomization) under p = 0.05, 1.5% truncated. Conservative on white noise (3.0%); a shared rhythm is still found (18 of 20 twelve-second records).
- `nullcoh_batch`, `nullpow_batch`: every CSV row records band, window, overlap, Welch segments (coherence), frequency range (power), seed, scaling and maximum lag (coherence), correction, alpha and plugin version. `nullcoh_batch` passes `'scale'` and `'maxlag'` through.
- README: when circular shifts and phase randomization overstate significance; the paired permutation stays the paired test of `nullcoh_contrast`, with Arnaud Delorme's check (about 7% for a corrected paired bootstrap against about 5% for the permutation, 12 subjects).
- New result fields: `scale`, `maxlag`, `winsec`, `overlap`. Version 0.5.2 in `res.version`, `out.version` and the menu.
- Unchanged for the same seed: every result of `phase`, `shift` and `pseudo`, and of `intersubject` with `'scale', 'none'`.
- Tests (kept with the development sources): run in MATLAB R2026b with EEGLAB 2026.1.0: 0 of 15 new tests fail, 0 of 32 core tests and 2 of 22 contrast tests (the two lines that describe EEGLAB itself) fail on 0.5.2; 13 of 15 new tests fail on 0.5.1.

## 0.5.1 (proposed, 2026-12-26; not released)

Correctness release after an independent review of 0.5.0. No new features.

- `nullcoh`: data with NaN or Inf, complex data, a pair naming one channel twice, a window with fewer than two Welch segments, and a band outside 0 to Nyquist are refused. A frequency bin with no power is NaN, not tested and never flagged (it used to be given a finite value).
- `nullcoh`: small null sets are used once per arrangement. A record with one allowed shift, or two trials, used to draw the same rearrangement `nsurr` times and count each copy, so about half of pure-noise records fell under p = 0.05; the smallest p is now 1/2 there.
- `nullcoh`: `pseudo` and `intersubject` rank the observed pairing among all re-pairings (every permutation), which is an exact permutation test. Through 0.5.0 the rank was among derangements only and ran about 6% at a nominal 5% with five subjects. The floor, 95th percentile and z still come from the derangements. New fields `n_distinct`, `null_set`, `surr_is_derangement`. `'nsurr', 0` returns observed values only.
- `nullcoh_contrast`: subject IDs (`EEG.subject`, `'subjects_a'`, `'subjects_b'`) are read and checked; the design is no longer guessed from the group sizes; B is put in A's order for a paired test; duplicates, a missing partner and a person in both groups are refused.
- `nullcoh_contrast`: a test whose values do not vary between conditions is undefined (NaN, never flagged, left out of the correction). In 0.5.0 identical conditions could come out at p = 0.031 with six pairs.
- `nullcoh_contrast`: p is the plus-one, tie-counting, two-tailed rank of the observed statistic among `statcond`'s own resampled statistics, the same on every EEGLAB version. Paired bootstrap is refused (EEGLAB's paired bootstrap is not centered on zero). A parametric request that EEGLAB would replace by a permutation test is refused.
- `nullcoh_contrast`: channel indices that point at different electrodes across recordings are refused; unequal recording lengths raise a warning; observed values use no surrogates and no random numbers.
- `nullpow`: NaN or Inf, unknown label codes, intervals outside the recording, flat units and malformed `'perms'` rows are refused. New field `min_p`.
- `nullpow_labels`: rest is cut only from time outside every block, kept or dropped; intervals holding a `boundary` event are dropped; the info text counts what was dropped.
- `pop_nullcoh`, `pop_nullpow`: numbers typed into the window are read without evaluating code; several datasets must share one channel order.
- README: volume conduction and imaginary coherency wording corrected (no claim about direction); both menu items in the install section; defaults for epoched data stated; validation limits stated.
- `nullcoh`: the time-shift p value ranks the observed alignment among all circular lags. Ranked among lags of at least one window only, as through 0.5.0, independent noise came out under p = 0.05 in 21% of three-window records, 14% at four windows and 7% at eight (1,000 records each); among all lags, 4.0%, 3.6% and 3.6%. The floor, 95th percentile and z still come from the far lags.
- After a second, independent review of the 0.5.1 draft (each point checked against the code with a test before it was taken):
  - `nullpow`: a power value that overflows to Inf is refused (it used to turn the A minus B difference into NaN, which counted as never exceeded and gave p = 0).
  - `nullcoh`: when some surrogates have no defined band coherence (a channel with no power in a surrogate's analysed samples), the band floor, z and p of that pair are NaN with a warning, as the per-frequency values already were; they used to count as below the observed value. The band correction counts defined tests only.
  - `nullcoh`, `nullpow`: a channel that is constant but not zero (0.1 everywhere, say) is treated as flat and refused, like an all-zero channel. Removing a floating-point mean used to leave residues near 1e-17 that passed as power.
  - `nullpow`: overlapping or repeated intervals, and a trial given twice, are refused: the same samples cannot count as two independent units.
  - `nullpow`: `'perms'` rows that list every relabeling once give the exact test; other rows are taken as random draws, rows repeated far more often than random draws allow are refused, and no p falls below the exact minimum (1/C, or 2/C with equal groups). Through the first 0.5.1 draft, 99 copies of one row gave p = 0.01 where the exact test cannot go below 0.33.
  - `nullcoh_contrast`: a condition where some datasets carry `EEG.subject` and others do not is refused (all IDs used to be dropped, which skipped the design checks). IDs given with `'subjects_a'`/`'subjects_b'` that disagree with the stored ones still replace them, with a warning.
  - Tests: an independent check of `statcond` (paired t and the exact 64 sign flips of six subjects) and one test per fix, in Octave and Python.
- Unchanged for the same seed: every observed value, all phase-randomization results, and the time-shift floor, 95th percentile and z.
- Checked in MATLAB R2026b and GNU Octave 8.4 with EEGLAB 2026.1.0, and in Octave with two December 2026 development versions.

## 0.5.0 (2026-12-23)
- Imaginary part of coherency reported beside every coherence value, against the same surrogates: band value, floor, 95th percentile, z, raw and corrected p, per-frequency values and flags (`icoh_*` fields of `nullcoh`), in the command-window report, the batch CSV and `nullcoh_plot(res, [], 'icoh')`.
- `nullcoh_contrast`: coherence (or imaginary coherency) in condition A against B across subjects, through EEGLAB's `statcond` (paired or unpaired; permutation, bootstrap or parametric), corrected across pairs and bands. P values are never reported below the exact minimum of the permutation test.
- README: the surrogate floor does not correct for volume conduction, stated next to the stable-sinusoid limit; pointer to EEGLAB STUDY statistics and LIMO for full group analyses.
- Python twin: imaginary coherency, with tests.
- Suggested by Arnaud Delorme.

## 0.4.0 (2026-12-15)
- Band power, condition A against condition B (or blocks against rest), by label permutation across trials or blocks, corrected across channels and frequencies (`nullpow`, `pop_nullpow`, `nullpow_batch`, `nullpow_plot`, `nullpow_report`, `nullpow_labels`).
- Second menu item: **Tools > Null-baseline band power (label permutation)**.
- Python twin of the band-power test, with tests.
- Pop-up window clicked through inside EEGLAB's own window; stored result, plot and history replay checked.

## 0.3.0 (2026-12-14)
- `nullcoh` and `pop_nullcoh` share every default.
- Spectrum plot of observed coherence against the surrogate floor and 95th percentile (`nullcoh_plot`).
- False discovery rate or Bonferroni correction across frequencies and channel pairs.
- Batch mode over a folder of `.set` files (`nullcoh_batch`), with a CSV of results.
- `quickstart_nullcoh.m` and `CITATION.cff`.
- BSD-3-Clause license at the repository root.

## 0.2.1 (2026-12-14)
- Runs inside EEGLAB on EEGLAB's sample data; example script; history command fix.

## 0.2.0 (2026-11-25)
- Inter-subject surrogates; Octave check against the Python twin.
