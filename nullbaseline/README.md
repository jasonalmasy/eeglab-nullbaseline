# nullbaseline: coherence against a surrogate null (EEGLAB plugin)

A coherence estimator returns a nonzero value on input that has no shared structure at all. That floor depends on the window length and on how many segments are averaged, so a raw coherence score cannot be read on its own. This plugin computes magnitude-squared coherence for chosen channel pairs and sets each value against a null distribution built by running surrogate data through the identical pipeline. It reports how far the observed value sits above that floor, corrects the p-values for testing many frequencies and pairs at once, plots each pair's spectrum against the null, and can run a whole folder of recordings in one call.

Version 0.4.0 adds a second test: band power in condition A against condition B (or blocks against rest), by label permutation, corrected across frequencies and channels (see **Band power** below).

Version 0.5.0 adds two things suggested by Arnaud Delorme (December 2026). The imaginary part of coherency is now reported beside every coherence value, against its own surrogate floor, because the floor alone does not correct for volume conduction (see **Limits to know about**). And `nullcoh_contrast` compares coherence between two conditions across subjects by calling EEGLAB's own `statcond`, then applies this plugin's correction across pairs and bands (see **Condition A against B across subjects**).

Version 0.5.1 is a correctness release. An independent review of 0.5.0 found inputs on which a result could look significant without evidence, and each one is closed here: data with missing samples (NaN) and recordings too short for more than one window are refused; with very few trials or subjects the same rearrangement is no longer counted many times; the trial and subject surrogates now rank the observed pairing among every re-pairing, and the time-shift surrogates among every circular lag, which is what keeps noise from being called significant on short records; `nullcoh_contrast` reads subject IDs, no longer guesses the design from the group sizes, never reports identical conditions as different, and computes p by one rule on every EEGLAB version; band power checks its labels, intervals and shuffles, and rest pieces can no longer hold task. See **What changed in 0.5.1** at the end.

The method follows Jason Adam Almasy's methods paper, DOI [10.5281/zenodo.23610782](https://doi.org/10.5281/zenodo.23610782).

Version 0.5.1. License: BSD-3-Clause, copyright Jason Almasy (see `LICENSE`).

## Status

**Run inside EEGLAB on EEGLAB's own sample data, in MATLAB R2026b and in GNU Octave 8.4.** The 0.5.1 changes were checked in MATLAB R2026b and GNU Octave 8.4 with EEGLAB 2026.1.0, and in Octave with two December 2026 development versions; the regression tests and check scripts are kept with the development sources, not in the plugin archive, and the paths starting with `../` below refer to them. On `sample_data/eeglab_data.set` the plugin registers, appears under **Tools**, its pop-up opens and runs and draws its plot, its results are stored, its history command re-runs to the identical result, and batch mode runs a folder of `.set` files (`../eeglab-check/`). With nothing linking two channels, the smallest raw per-frequency p was 0.006 out of 128 frequencies tested, and after the false-discovery-rate correction no frequency passed (smallest corrected p 0.42). Real-data negative controls give no effect (O1 from one minute with O2 from another: phase p = 0.36, shift p = 0.39; epoched trials offset against each other: pseudo-pair p = 0.57), while O1-O2 alpha gives p = 0.001. On the same recording the Python twin agrees with the MATLAB code to 5e-13 on every band statistic. On synthetic data (`../octave-check/`), Octave and Python agree to 2e-13 on five subjects with exact inter-subject surrogates, and the random-draw methods gave p between 0.47 and 0.68 on independent noise and p = 1/200 on a shared 10 Hz rhythm (measured with 0.2.0 in November 2026; not repeated with the 0.5.1 rank rule). The Python version is tested in full (`../python/test_output.txt`) and its estimator matches `scipy.signal.coherence` to within 6e-16 with the same window.

The 0.5.2 changes (per-subject scaling, the truncated time-shift test, settings columns in the batch files) ran in MATLAB R2026b and GNU Octave 8.4 with EEGLAB 2026.1.0, and in the Python twin.

The code avoids toolboxes and newer syntax so it runs on MATLAB and on Octave (run in MATLAB R2026b and Octave 8.4): plain `fft`, `bsxfun`, `sort`, `rand`, `circshift`; no Signal Processing or Statistics Toolbox.

## Install

1. Copy the `nullbaseline` folder into the `plugins` folder of your EEGLAB installation.
2. Start EEGLAB. Two menu items appear: **Tools > Null-baseline coherence (surrogates)** and **Tools > Null-baseline band power (label permutation)**.

`nullcoh.m` also runs on its own, without EEGLAB, on any channels x samples (x trials) array.

## Usage

Quickest start: start EEGLAB, then type `quickstart_nullcoh`. It tests alpha coherence between O1 and O2 on EEGLAB's sample recording and draws the plot. A longer worked example covering all four methods and batch mode is in `example_nullcoh.m`.


From the menu: load a dataset (or select several, one per subject, for inter-subject surrogates), choose **Tools > Null-baseline coherence (surrogates)**, and fill in the window. Channel pairs can be indices (`1 2; 3 4`) or labels (`O1 O2; F3 F4`).

From the command line:

```matlab
EEG = pop_nullcoh(EEG, 'pairs', [1 2; 3 4], 'band', [8 12], 'winsec', 2, ...
      'overlap', 0.5, 'nsurr', 1000, 'method', 'phase', 'seed', 1);
EEG.etc.nullbaseline          % results
```

Several subjects at once (inter-subject surrogates, the default with three or more datasets):

```matlab
ALLEEG(1:8) = pop_nullcoh(ALLEEG(1:8), 'pairs', {'Fz' 'Cz'}, 'band', [8 12]);
res = nullcoh({S1.data, S2.data, S3.data, S4.data, S5.data}, 250, [1 2]);
```

Without EEGLAB:

```matlab
res = nullcoh(data, srate, [1 2], 'band', [8 12], 'winsec', 2, 'nsurr', 1000, ...
              'method', 'shift', 'seed', 7);
```

The command window prints one row per pair: observed, floor, 95th percentile, corrected, z, raw p and corrected p, then the frequencies that pass the correction, then the same table for the imaginary part of coherency. A figure shows each pair's observed coherence spectrum (blue) against the surrogate floor (gray) and 95th percentile (orange, dashed), with the band shaded and black squares along the top at frequencies that survive the correction. Redraw it any time with `nullcoh_plot(EEG)`, draw the imaginary part instead with `nullcoh_plot(EEG, [], 'icoh')`, or turn it off with `'plot', 'off'`. The call is written to the EEGLAB history so it can be repeated in a script.

A whole folder at once:

```matlab
out = nullcoh_batch('/data/study1', 'pairs', {'O1' 'O2'; 'F3' 'F4'});   % each file on its own
out = nullcoh_batch('/data/study1', 'pairs', {'O1' 'O2'}, 'mode', 'pooled');  % files as subjects
```

`nullcoh_batch` loads every `.set` file in the folder and writes `nullcoh_results.csv` there, one row per file and pair, with raw p, p corrected across that file's pairs, and p corrected across the whole batch, followed by the imaginary part of coherency (observed, floor, raw p, p corrected across that file's pairs). Since 0.5.2 every row also records the settings that produced it: band, window, overlap, Welch segments, seed, scaling, maximum lag, correction, alpha and plugin version, so a row can be reproduced on its own. `nullpow_batch` rows record band, frequency range, window, overlap, seed, correction, alpha and version the same way. Channel labels are looked up in each file, so files may order their channels differently. `'mode', 'pooled'` treats the files as subjects and tests them together with inter-subject surrogates.

### Options

| key | meaning | default (`pop_nullcoh` / `nullcoh`) |
|---|---|---|
| `pairs` | P x 2 channel indices, or a P x 2 cell array of labels (pop only) | `[1 2]` / required |
| `band` | `[fmin fmax]` in Hz, inclusive | `[8 12]` |
| `winsec` | Welch window length in seconds | `2` |
| `overlap` | fraction of each window shared with the next, 0 to below 1 | `0.5` |
| `nsurr` | number of surrogates | `1000` |
| `method` | `'intersubject'`, `'phase'`, `'shift'`, `'truncshift'` (0.5.2) or `'pseudo'` | `'intersubject'` with 3 or more datasets, else `'phase'` |
| `scale` | `'unit'`: each subject's channel scaled to unit variance before the subjects are pooled; `'none'`: pooled as recorded (`nullcoh` only, 0.5.2) | `'unit'` for `'intersubject'`, else `'none'` |
| `maxlag` | `'truncshift'` only: largest shift each way, in seconds (`nullcoh` only, 0.5.2) | a quarter of the record |
| `seed` | integer seed; empty for unseeded | `1` |
| `correction` | `'fdr'` (Benjamini-Hochberg), `'bonferroni'` or `'none'`, across frequencies and across pairs | `'fdr'` |
| `alpha` | level for the per-frequency significance flags (`nullcoh` only) | `0.05` |
| `plot` | `'on'` or `'off'` (pop only) | `'on'` |

`pop_nullcoh` and `nullcoh` share every default, with one exception: opened from the menu on a single epoched dataset, the window preselects pseudo-pairs, while a script that names no method gets phase randomization. The history line always names the method, so replaying it gives the same answer. Give `'method'` explicitly for epoched data.

### Output: `EEG.etc.nullbaseline`

| field | contents |
|---|---|
| `freqs` | frequency of each bin (Hz) |
| `band`, `inband` | the band, and which bins fall inside it |
| `pairs`, `pairlabels` | channel pairs and their labels |
| `method`, `nsurr`, `seed`, `srate`, `nwin`, `noverlap` | settings used (window and overlap in samples) |
| `nsegments` | K, the number of segments averaged (across all trials and subjects) |
| `nsubjects` | number of datasets pooled |
| `exact` | true when the whole null set was used, each arrangement once, so the null has no sampling error |
| `n_distinct`, `null_set` | how many different arrangements the method can produce besides the observed one, and what they are |
| `min_p` | the smallest p the surrogates can give, 1/(N+1); when it is not below `alpha` nothing can be flagged and the floor is descriptive only |
| `surr_is_derangement` | which of the ranked surrogates have fully broken pairing: re-pairings in which no trial or subject keeps its own partner, and shifts of at least one window. For `pseudo` and `intersubject` the floor, 95th percentile and z are taken from these; for `shift` they come from a separate set of far-lag draws (the same draws as 0.5.0), or from these when every lag is enumerated |
| `obs_spec` | observed coherence per pair and frequency |
| `floor_spec`, `p95_spec` | surrogate mean and 95th percentile per pair and frequency |
| `obs_band` | observed coherence averaged over the band |
| `floor_band` | mean of the surrogate band values: the floor |
| `p95_band` | 95th percentile of the surrogate band values |
| `corrected_band` | observed minus floor |
| `z_band` | (observed minus floor) / standard deviation of the surrogates |
| `p_band` | empirical p-value, (k+1)/(N+1), with k the number of surrogates at or above the observed value |
| `surr_band` | the full surrogate distribution of band values, P x N |
| `p_band_corr` | `p_band` corrected across pairs |
| `p_spec` | raw empirical p per pair and frequency (NaN at 0 Hz, and at any frequency where a channel has no power) |
| `p_spec_corr` | `p_spec` corrected across all frequencies above 0 Hz, within each pair |
| `sig_spec` | true where `p_spec_corr` is below `alpha` |
| `correction`, `alpha` | the correction and level used |
| `icoh_spec` | imaginary part of coherency per pair and frequency, signed (computed from X times the conjugate of Y); the sign flips when the two channels are swapped and does not by itself show which channel leads or drives |
| `icoh_band`, `icoh_floor_band`, `icoh_p95_band`, `icoh_corrected_band`, `icoh_z_band` | the absolute imaginary part averaged over the band, and the same statistics as for coherence, against the same surrogates |
| `icoh_p_band`, `icoh_p_band_corr`, `icoh_surr_band` | its empirical p, the p corrected across pairs, and its surrogate distribution |
| `icoh_floor_spec`, `icoh_p95_spec`, `icoh_p_spec`, `icoh_p_spec_corr`, `icoh_sig_spec` | per-frequency floor, 95th percentile, raw and corrected p, and flags for the absolute imaginary part |
| `options` | the options passed to `pop_nullcoh` |

## Condition A against B across subjects: `nullcoh_contrast` (new in 0.5.0)

The surrogate floor answers one question: is there any coherence here beyond what the estimator gives on unlinked signals. It does not say whether coherence differs between two conditions. With long recordings the floor is tiny, so neighboring electrodes clear it in every condition, and the scientific question moves to the contrast.

`nullcoh_contrast` does not bring its own test for that. It collects one value per subject, condition, channel pair and band, and hands the two conditions to EEGLAB's `statcond`. The test statistic and the shuffles are `statcond`'s. The plugin then corrects the p values across every pair and band tested, with the same false discovery rate (or Bonferroni) routine as everywhere else in the plugin. Needs EEGLAB on the path.

```matlab
% 12 subjects, each recorded in both conditions (paired); EEG.subject set
out = nullcoh_contrast(ALLEEG(1:12), ALLEEG(13:24), 'paired', 'on', ...
      'pairs', {'Fz' 'F2'; 'Fpz' 'AFz'}, 'bands', [4 8; 8 12; 12 30]);
out.p_corr                         % pairs x bands, corrected

% data arrays instead of datasets, two separate groups, imaginary part
out = nullcoh_contrast(groupA, groupB, 'paired', 'off', 'srate', 256, ...
      'pairs', [1 2; 3 4], 'measure', 'icoh', 'statmethod', 'perm', 'naccu', 10000);
```

| key | meaning | default |
|---|---|---|
| `pairs` | P x 2 channel indices, or a P x 2 cell array of labels, looked up in each dataset | `[1 2]` |
| `bands` | one `[fmin fmax]` row per band, in Hz, inclusive | `[8 12]` |
| `measure` | `'coh'` (magnitude-squared coherence) or `'icoh'` (absolute imaginary part of coherency) | `'coh'` |
| `value` | `'observed'`, or `'corrected'`: the value minus that recording's own surrogate floor (`'nsurr'`, `'method'`) | `'observed'` |
| `paired` | `'on'`, `'off'` or `'auto'` | `'auto'`: needs subject IDs; paired when A and B hold the same people, unpaired when they share nobody |
| `subjects_a`, `subjects_b` | subject IDs, one per entry; override `EEG.subject` | none |
| `statmethod`, `naccu` | passed to `statcond` as `'method'` and `'naccu'`: `'perm'`, `'param'`, or `'bootstrap'` for unpaired designs | `'perm'`, `5000` |
| `correction`, `alpha` | across all pairs and bands | `'fdr'`, `0.05` |
| `winsec`, `overlap`, `seed` | as in `nullcoh`; the seed also fixes `statcond`'s shuffles | `2`, `0.5`, `1` |
| `outfile` | CSV to write, one row per pair and band | none |

The output holds the collected values (`values_a`, `values_b`, pairs x bands x subjects), their means and difference, `statcond`'s statistic `t` and its p values exactly as returned (`p_statcond`), the p values used (`p`), the corrected p values (`p_corr`), the flags (`sig`), which tests were undefined (`undefined`), the subject IDs and the order B was put in (`subjects_a`, `subjects_b`, `order_b`), the number of Welch segments per recording (`nsegments_a`, `nsegments_b`), and what ran (`eeglab_version`, `statcond_file`, `p_rule`).

**Who is who.** A paired test is right only when entry k of A and entry k of B are the same person, and an unpaired test only when the groups share nobody. The number of entries cannot tell these apart: two unrelated groups of twelve are not twelve pairs, and a matched design that lost one recording is not two independent groups. So the design is never guessed from the group sizes. With subject IDs (`EEG.subject`, or `'subjects_a'` and `'subjects_b'`) a paired design must hold the same people in both conditions and B is put in A's order whatever order it came in; an unpaired design must hold different people; a person listed twice in one condition is refused (average or drop repeated sessions first). Without IDs, say `'paired', 'on'` or `'off'`; `'on'` then pairs by position and warns that it did.

**The same electrodes and the same length.** Channel labels are looked up in each recording and must be unique there. Channel indices are checked too: if they point at differently named electrodes in different recordings the call is refused. Raw coherence is biased upward by about one over the number of averaged segments, so recordings of different length can create or hide a difference; the function warns when lengths differ. Trim to a common length, or use `'value', 'corrected'`.

**The p value, on every EEGLAB version.** For `'perm'` and `'bootstrap'` the plugin takes the resampled statistics that `statcond` returns and ranks the observed statistic among them by one fixed rule: each tail is (1 + count)/(naccu + 1), a resample that ties the observed statistic counts, and p is twice the smaller tail, at most 1 (Phipson and Smyth, 2010). EEGLAB adopted this rule in late December 2026; EEGLAB 2026.1.0 and earlier return p = 0 when no resample beats the observed statistic. Computing it here gives the same p whichever EEGLAB is installed; `p_statcond` keeps what `statcond` itself returned. p is also never below the smallest value the design can give (`out.min_p`): 2/(naccu+1), and for a permutation test 2/2^n for n paired subjects or 2/C(nA+nB, nA) for two groups. With three paired subjects that is 0.25, so at least six pairs are needed for p below 0.05; the function says so when a design cannot pass.

**When there is nothing to test.** If the values do not vary between the conditions (every paired difference is the same, identical conditions being the plain case, or both groups are constant), the t statistic is 0/0. Such a test is marked `undefined`: its p is NaN, it is never flagged, and it is left out of the correction.

**The paired test is the permutation test.** Arnaud Delorme (UCSD) checked in December 2026 that with equal chances for each condition the paired bootstrap still gave about 7% false positives at p < 0.05 with 12 subjects, against about 5% for the paired permutation, so the permutation stays the paired test here even once EEGLAB's bootstrap is corrected.

**Not offered, and why.** The paired bootstrap is refused: EEGLAB's paired bootstrap draws each value from the other condition two times in three, so its null is not centered on "no difference" (measured: paired differences of +1 come back averaging -0.33). Use `'perm'` for paired designs. A parametric request is refused on an EEGLAB that would silently replace it by a permutation test (EEGLAB 2026.1.0 without the Statistics Toolbox).

**For anything larger, use EEGLAB's own group statistics.** More than two conditions, several factors, covariates, or cluster correction over channels and time belong in EEGLAB's STUDY statistics or in the LIMO EEG toolbox (Pernet et al., 2011). `nullcoh_contrast` covers the two-condition contrast on coherence features and nothing more.

**Checked** (0.5.1, `tests/test_nullbaseline_v051_eeglab.m`, GNU Octave 8.4 with the statistics functions of EEGLAB 2026.1.0 and of two December 2026 development versions): identical conditions are never flagged; a subject listed twice, missing from one condition or present in both groups is refused; B in any order gives the same result as B in A's order; p equals the plus-one rank of `statcond`'s own statistics on every version; a planted difference is found, paired and unpaired; 20 groups with nothing planted flag nothing.

## Band power: condition A against B (new in 0.4.0)

A second menu item, **Tools > Null-baseline band power (label permutation)**, asks whether EEG power differs between two conditions, and answers with a null built from the recording itself: the condition labels are shuffled across trials (or blocks) and the same difference is recomputed each time. Nothing is assumed about the shape of the power distribution, and a trial or block always moves as a whole, so whatever depends inside it stays inside it.

The two conditions can be:

- **Epoched data:** event types at time 0 of each epoch, for example `'typesA', {'square'}, 'typesB', {'rt'}`.
- **Continuous data, block against rest:** a block event type and a block length, for example `'blocktype', 'stim', 'blocklen', 20`. Each block is one A unit; the stretches between blocks are cut into pieces of the same length as B units (`'gap'` seconds are left out on each side of a block). Rest never holds task: a block that is dropped as a unit because it overlaps an earlier block or runs past the end of the recording is still kept out of rest, and any interval that holds an EEGLAB `boundary` event is dropped.
- **Continuous data, two event types:** `'typesA'`, `'typesB'` and `'blocklen'`; each event opens one interval.

From the command line:

```matlab
EEG = pop_nullpow(EEG, 'typesA', {'square'}, 'typesB', {'rt'}, ...
      'band', [8 12], 'freqrange', [1 40], 'nperm', 5000, 'seed', 1);
EEG.etc.nullbaseline_power      % results
res = nullpow(data, srate, labels, 'chans', [1 2 3]);   % without EEGLAB
out = nullpow_batch('/path/to/folder', 'blocktype', 'stim', 'blocklen', 20, 'chans', {'O1' 'O2'});
```

**What is computed.** Each unit (a trial, or an interval of continuous data) gets a Welch power spectrum: Hann window (`'winsec'`, default 2 s, shortened to the unit when the unit is shorter), mean removed per segment, 50% overlap, in decibels. The statistic at each channel and frequency is the mean power of the A units minus the mean of the B units, in dB, and the band statistic is the same on the band's mean power (`'band'`, default 8-12 Hz). Shuffles keep the number of A and B units. The p value is two-sided, (k+1)/(N+1), with k the number of shuffles at least as far from zero as the observed difference; when every distinct relabeling numbers no more than `'nperm'`, all of them are used, the null is exact and p = k/N. With equal groups the swapped labeling gives the same distance from zero, so the smallest exact p is 2/C(n, nA).

**What the shuffle assumes.** Shuffling labels is valid when whole units could have carried either label under the null. Neighboring pieces of one rest period, a condition that always comes first, slow drift or a session effect break that, however long the blocks are. Use a randomized or counterbalanced design and report the dB difference descriptively where no valid shuffle exists. This test compares trials or blocks inside one recording; it is not a test across people.

**Input checks.** Data with NaN or Inf are refused, labels may hold only 1, 2 and 0 (left out), intervals must lie inside the recording, a unit with no power at a tested frequency (a flat channel) is refused, and a supplied `'perms'` matrix must hold true relabelings.

**Scale.** The stored spectra (`mean_a_db`, `mean_b_db`) are the two-sided density at the positive frequencies: 3.01 dB below a one-sided Welch estimate such as MATLAB's `pwelch` at every bin except 0 Hz and Nyquist. The offset is the same in A and B and cancels in every difference. The band value is the mean density across the band, not the integrated power.

**Many tests at once.** Every channel at every frequency in `'freqrange'` (default 1-40 Hz) is one test, and the band test runs once per channel. P values are corrected across all channel-by-frequency tests together, and the band p values across channels (`'correction'`: `'fdr'` by default, `'bonferroni'` or `'none'`); raw p is always kept. The smallest p N shuffles can give is 1/(N+1), so with many tests a lone effect cannot pass the correction unless N is large: with 32 channels and 79 frequencies (2,528 tests), a single hit under FDR needs N of at least about 50,000. The function warns when this is the case, and says how many shuffles would let one hit through. Narrowing `'freqrange'` or `'chans'` to what the question is about is the cheaper fix.

**Batch.** `nullpow_batch` runs the same analysis on every `.set` file in a folder, looks channel labels up in each file, and writes `nullpow_results.csv`: one row per file and channel, with the band power in A and B, the difference, raw p, p corrected across that file's channels, p corrected across the whole batch, and the number of frequencies flagged.

**Output: `EEG.etc.nullbaseline_power`.** `freqs`, `chans`, `chan_labels`, `unit` (`'trial'` or `'interval'`), `n_a`, `n_b`, `mean_a_db`, `mean_b_db`, `diff_db`, `p`, `p_corr`, `sig` (channels x frequencies); `band`, `band_a_db`, `band_b_db`, `band_diff_db`, `p_band`, `p_band_corr`, `sig_band` (per channel); `nperm`, `exact`, `correction`, `alpha`, `seed`, `settings`; and from the pop-up, `units` (how the units were built) and `options`.

**Checked on EEGLAB's sample recording** (`../eeglab-check/check_v040.m`, under GNU Octave 8.4): with condition labels assigned at random to the 80 epochs around the `square` events, 5.2% of 50,560 raw p values fell under 0.05 and 1.0% under 0.01, and in the alpha band, with enough shuffles for one hit to pass, none of 20 random splits flagged anything. Fake 10 s blocks in the continuous recording flagged nothing. A 10 Hz rhythm added to O1 and O2 in the A epochs only was found at O1 and O2, at 9.5-10.5 Hz and nowhere else. The Python twin (`../python/nullbaseline.py`, `nullpow`) gives the same p values as the MATLAB code on the same shuffles (difference 0) and the same dB differences to 1e-14.

## Method

**Coherence.** For each pair, the data are cut into segments of `nwin` samples, stepping by `nwin - noverlap`. In epoched data the segments are taken inside each trial and pooled, so K = segments per trial x trials. Each segment has its mean removed, is multiplied by a symmetric Hann window and transformed with the FFT. Auto- and cross-spectra are summed over the K segments, and coherence is |Sxy|^2 / (Sxx Syy) at each frequency from 0 to Nyquist. The band value is the mean over the bins inside the band.

**Surrogates.** Each surrogate is passed through exactly the same estimator, with the same window, overlap and band.

- `phase`: each channel is phase-randomized independently. The FFT of the whole channel (of each trial, when epoched) keeps its amplitudes and gets uniform random phases, mirrored so the signal stays real. Each channel's power spectrum is preserved; the phase relation between the channels is destroyed.
- `shift`: the second channel is circularly shifted by a random lag drawn uniformly between one window and the record length minus one window (per trial when epoched). Each channel's full time structure is kept; their alignment is broken. Needs at least two windows of data per record. The floor, the 95th percentile and z come from those lags of at least one window, drawn as in 0.5.0. The p value ranks the observed alignment among all circular lags, from one sample to one sample short of the record, each equally likely (0.5.1). The reason: two lags a few samples apart give nearly the same surrogate, so on a short record the far lags behave like a handful of independent draws, and a rank among them alone calls noise significant. Measured on independent noise, 1,000 records per length: with the far lags only, p fell under 0.05 in 21% of three-window records, 14% at four windows and 7% at eight; ranked among all lags, 4.0%, 3.6% and 3.6%. When the record has no more lags than `nsurr`, every lag is used once. Coherence is still found on short records (a shared 9-11 Hz rhythm: 96 to 100 of 100 four-window records). The price is power for the imaginary part on short records with a small delay: a slightly shifted copy of a truly coupled pair still looks coupled, so neighbors of the observed alignment can exceed it. With channel 2 delayed by one sample, the imaginary part was found in 1 of 100 four-window records and 11 of 100 at eight windows (phase randomization: 22 and 85), and in 100 of 100 at thirty windows with either method. For the imaginary part on short records use phase randomization, or record longer.
- `truncshift` (0.5.2): the truncated time-shift test (Harris, 2020). The central part of channel X (the record minus `maxlag` samples at each end, a quarter of the record each way by default) is compared with channel Y shifted by every lag from `-maxlag` to `+maxlag` inside the record, with no wrap-around, so no seam joins the record's end to its start. p = (number of lags, the observed one included, whose coherence is at least the observed) / (maxlag + 1), Harris's conservative rule; the smallest p is 1/(maxlag + 1). The observed value reported is the coherence of the central part, and the floor comes from the lags of at least one window. Use it for slow, narrow rhythms on short records (see Limits), where `shift` and `phase` overstate significance. It is conservative on noise (1.5 to 3 in 100 records under 0.05 where 5 are allowed) and still finds a shared rhythm: a 9-11 Hz rhythm at the noise level in 18 of 20 twelve-second records, 20 of 20 at thirty seconds. With epoched data the same lag is applied to every trial.
- `intersubject` (the default with three or more datasets): channel X of each subject is paired with channel Y of a different subject, who was never recorded with them. Each subject's own signals keep all their structure, including anything time-locked to a shared stimulus or task, and only the within-subject link is broken. Coherence that survives this pairing is not coupling inside a person; it is something every subject shares, such as the task, the stimulus or the recording setup. The null set is every re-pairing of the subjects: all orders of channel Y across subjects other than the observed one (5 for three subjects, 23 for four, 119 for five, 719 for six). Ranking the observed pairing among all of them is what makes the p value a valid permutation p. If their number is no larger than `nsurr`, every one is used once and the null is exact; otherwise `nsurr` random orders are drawn. The floor, the 95th percentile and z are taken from the re-pairings in which no subject keeps their own partner (derangements: 2, 9, 44, 265), so they describe fully broken pairing. The smallest attainable p is 1/(N+1), so four subjects are needed for p below 0.05. (Through 0.5.0 the p value used the derangements only, which made it slightly too small: on independent data about 6% of results fell under 0.05 with five subjects.) Records are trimmed to the shortest one and to the fewest trials. Since 0.5.2 each subject's channels are scaled to unit variance before the subjects are pooled (`'scale', 'unit'`, the default for this method). The pooled spectra weight each subject by its power, so when subjects differ in overall amplitude, a loud subject's X paired with its own loud Y dominates the observed sum, and re-pairings that put loud with quiet are not exchangeable with it. Measured on independent noise with five subjects whose amplitudes differ (log-normal, standard deviation 1 on the log scale), 600 records: unscaled, 26.7% fell under p = 0.05; scaled, 2.5%; with equal amplitudes, scaled, 5.2%. Scaling uses each record alone, so every re-pairing stays exactly as likely as the observed one. `'scale', 'none'` reproduces 0.5.1. For dyads or groups recorded together (hyperscanning), put each recording session in one dataset; inter-subject pairing then crosses sessions.

  This is the default because inter-subject surrogates are preferred wherever more than one subject's data exist: Aneta Stefanovska (Lancaster University) gave the author that advice in November 2026, and the surrogate family is reviewed in Lancaster, Iatsenko, Pidde, Ticcinelli and Stefanovska (2018). The test case shows why it matters: a rhythm driven identically in every subject reads as highly significant against phase-randomized surrogates (p = 0.002) and correctly as nothing against inter-subject surrogates (p = 0.30).
- `pseudo`: epoched data only. Channel X from each trial is paired with channel Y from another trial (no replacement). As for subjects, the p value ranks the observed pairing among all re-pairings of the trials, and the floor comes from those in which no trial keeps its own partner. With few trials every re-pairing is used once (two trials have one, so the smallest p is 1/2). Zimmermann et al. (2024, *Imaging Neuroscience*) describe this pseudo-pair approach; Burgess (2013, *Frontiers in Human Neuroscience*) is a cautionary note on how such comparisons are interpreted.

**Statistics.** From the N surrogate band values (for `pseudo` and `intersubject`, the floor, percentile and z use the derangements among them and p uses all N): the floor is their mean, the 95th percentile uses linear interpolation between order statistics (h = (N-1) x 0.95, the same rule in MATLAB and Python, rather than MATLAB's `prctile`), z uses the N-1 standard deviation, and p = (k+1)/(N+1). The smallest p that N surrogates can give is 1/(N+1).

**Many tests at once.** The spectrum is tested at every frequency above 0 Hz, each with its own rank p against the surrogates at that frequency, so with a 2 s window at 128 Hz that is 128 tests per pair. Some of those will fall below 0.05 by chance; a lone spike is the expected result on noise. The per-frequency p values are therefore corrected across all frequencies within each pair, and the band p values across pairs. The default is the Benjamini-Hochberg false discovery rate (sort the m p-values, multiply the i-th smallest by m/i, take the running minimum from the largest down, cap at 1); `'bonferroni'` multiplies each by m. Raw p is always kept beside the corrected p. With N surrogates no corrected p can fall below m/(N+1) under Bonferroni, so use enough surrogates for the number of tests.

**Reproducibility.** With `seed` set, a run repeats exactly in the same program. MATLAB, Octave and Python use different random number generators, so the same seed gives different surrogate draws in each; summary values agree to within surrogate sampling error, not digit for digit.

## What the tests show (Python reference; Octave matches it, see Status)

From `../python/test_output.txt`:

- Two independent white-noise channels, 40 seeds per method: median p was 0.37 (phase), 0.40 (shift) and 0.46 (pseudo); p < 0.05 in 3, 3 and 1 of 40 seeds, close to the 2 of 40 expected by chance.
- The floor follows 1/K: with no overlap, floor x K stayed between 0.95 and 1.07 for K from 4 to 128, and the log-log slope was -0.996. At K = 4 the floor on pure noise was 0.246; at K = 128 it was 0.008.
- A shared 10 Hz rhythm at equal power to the noise: band coherence 0.79 against a floor of 0.018 (phase) or 0.010 (shift), z = 72 and 157, p = 1/500, the smallest possible. Epoched with pseudo-pairs: 0.57 against 0.026, z = 29.

- Inter-subject surrogates, eight subjects of 60 s, default 2 s window: independent noise gave median p 0.72 over 20 seeds (p < 0.05 in 1 of 20); coupling inside each subject gave 0.79 against a floor of 0.002, p = 1/500; a drive shared identically by all subjects gave 0.78 against an inter-subject 95th percentile of 0.79, p = 0.30, where phase surrogates gave p = 0.002. With five subjects all 119 re-pairings are used (0.5.1).

## Limits to know about

**Stable sinusoids.** A perfectly stable sinusoid at the same frequency in both channels survives both continuous-data surrogates. Two pure sinusoids at one frequency keep a fixed phase difference across segments however their phases are drawn, and shifting a sinusoid only changes its phase. In the test, observed coherence was 0.559 against a floor of 0.561 (phase) and 0.561 (shift), p = 0.71 and 0.74. The null then sits high and the test is conservative: it will not call such a signal coupled. Real rhythms whose phase wanders, as alpha does, are tested properly (the case above). Line noise and stimulation artifacts are the stable sinusoids most likely to meet this in practice; remove them before testing. For epoched data whose phase is fixed within trials and varies between them, pseudo-pairs handle this case.

**Slow, narrow rhythms on short records (0.5.2).** Circular shifts and phase randomization both treat the record as one turn of a loop. When a rhythm's amplitude holds for about as long as the record or longer, the seam where the record's end meets its start, and the fixed phase relations phase randomization keeps, make the null too narrow, and independent channels come out significant too often. Measured on two independent channels carrying a 10.25 Hz rhythm whose amplitude has a correlation coefficient of 0.999 per sample (about 8 s), records of three 2 s windows, 400 records each: `shift` flagged 8.0% and `phase` 19.5% under p = 0.05; at a coefficient of 0.9999 (about 80 s) `shift` flagged 26.0%. The truncated time-shift test flagged 1.5% in both settings. If a rhythm in your data stays steady over several seconds and the records are short, use `'method', 'truncshift'`, or record longer.

**Volume conduction.** The surrogate floor describes the selected null model. It does not correct for volume conduction or a common reference. It tests only whether coherence is above chance. Two electrodes that pick up the same source through the scalp, or share a reference, are coherent for that reason alone, and that coherence is real signal structure: every surrogate method here destroys it, so it clears the floor. On EEGLAB's sample recording, O1 and O2 in the alpha band give coherence 0.70 against a floor of 0.007 (p = 0.001), and most of that can be one occipital source seen by both electrodes. Clearing the floor is therefore not evidence of coupling between brain areas, least of all for neighboring electrodes.

**The imaginary part of coherency as a complement.** With same-instant mixing of independent sources, the imaginary part of the cross-spectrum is zero on average, so volume conduction alone does not raise it (Nolte et al., 2004). In a finite recording it is not exactly zero, and mixing of sources that themselves interact, a common input arriving with different delays, filtering and referencing can all affect it. A value above its floor points to structure with a nonzero phase lag; it does not identify interacting brain areas or a causal direction, and because phase wraps, the sign alone does not show which channel leads. The plugin reports its absolute value for every pair, band and frequency, tested against the same surrogates (`icoh_*` fields, the second table in the command window, `nullcoh_plot(EEG, [], 'icoh')`). Read the two together: a pair that clears the coherence floor but not the imaginary one shows no sign of lagged coupling, and on the same O1-O2 alpha example the imaginary part is 0.026 against a floor of 0.048 (p = 0.96). In `check_v050.m`, a source mixed into two channels at the same instant gave coherence 0.80 (p = 0.002) and an imaginary part below its floor (p = 0.98); the same source arriving 23 ms later in the second channel gave an imaginary part of 0.86 against a floor of 0.05 (p = 0.002), with the sign expected for that delay. The imaginary part is conservative in the other direction: true coupling at zero lag is invisible to it, and its size depends on the lag as well as on the strength of the coupling, so a small value does not prove there is no interaction. Source-level analysis is the fuller answer when the question is which brain areas interact.

## References

- Almasy, J. A. (2026). Conditioning Destroys the Evidence It Protects: Null Construction for REG and Composite Consciousness Measurements. Zenodo. https://doi.org/10.5281/zenodo.23610782
- Maris, E., Oostenveld, R. (2007). Nonparametric statistical testing of EEG- and MEG-data. *Journal of Neuroscience Methods* 164, 177-190. (Label permutation across trials.)
- Phipson, B., Smyth, G. K. (2010). Permutation p-values should never be zero. *Statistical Applications in Genetics and Molecular Biology* 9(1), Article 39.
- Benjamini, Y., Hochberg, Y. (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society B* 57, 289-300.
- Nolte, G., Bai, O., Wheaton, L., Mari, Z., Vorbach, S., Hallett, M. (2004). Identifying true brain interaction from EEG data using the imaginary part of coherency. *Clinical Neurophysiology* 115, 2292-2307.
- Delorme, A., Makeig, S. (2004). EEGLAB: an open source toolbox for analysis of single-trial EEG dynamics including independent component analysis. *Journal of Neuroscience Methods* 134, 9-21. (`statcond` is part of EEGLAB.)
- Pernet, C. R., Chauveau, N., Gaspar, C., Rousselet, G. A. (2011). LIMO EEG: a toolbox for hierarchical linear modeling of electroencephalographic data. *Computational Intelligence and Neuroscience* 2011, 831409.
- Zimmermann et al. (2024). *Imaging Neuroscience*. (Pseudo-pair surrogates.)
- Burgess (2013). *Frontiers in Human Neuroscience*. (A cautionary note on interpreting such comparisons.)
- Harris, K. D. (2020). A shift test for independence in generic time series. arXiv:2012.06862. (The truncated time-shift test, `'truncshift'`.)
- Lancaster, G., Iatsenko, D., Pidde, A., Ticcinelli, V., Stefanovska, A. (2018). Surrogate data for hypothesis testing of physical systems. *Physics Reports* 748, 1-60. https://doi.org/10.1016/j.physrep.2018.06.001

## What changed in 0.5.2 (proposed)

| In 0.5.1 | In 0.5.2 |
|---|---|
| Inter-subject surrogates pooled subjects as recorded: with subjects of unequal amplitude, 26.7% of noise records fell under p = 0.05 | Each subject's channels are scaled to unit variance first (default for `intersubject`): 2.5%; `'scale', 'none'` keeps the 0.5.1 behavior |
| Only circular shifts and phase randomization for single recordings, both too liberal for slow, narrow rhythms on short records (8.0% and 19.5%) | New `'truncshift'` method, the truncated time-shift test: 1.5% |
| Batch CSV rows did not record the settings that produced them | Band, window, overlap, segments, seed, scaling, maximum lag, correction, alpha and version are columns of every row |
| The paired permutation was the paired test of `nullcoh_contrast` | Unchanged, and documented with Arnaud Delorme's 7% against 5% check |

Nothing was removed. Defaults are unchanged except scaling for `intersubject`, the one default that raised false alarms. Every other method gives the same result as 0.5.1 for the same seed.

## What changed in 0.5.1

| In 0.5.0 | In 0.5.1 |
|---|---|
| A NaN sample gave an undefined coherence that then counted as beating every surrogate (smallest p, every frequency flagged) | Data with NaN or Inf are refused |
| One Welch segment gave coherence 1 and was tested | At least two segments are required |
| A bin with no power was given a made-up finite value | It is NaN, is not tested and is never flagged |
| With one allowed shift, or two trials, the same rearrangement was drawn `nsurr` times and counted each time | A small null set is used once per arrangement; the smallest p is 1/(arrangements + 1) |
| Time-shift p ranked the observed value among lags of at least one window only, which flagged about one noise record in five at three windows | The rank is among all circular lags (about 4 in 100 at every length tested); the floor still comes from the far lags |
| Trial and subject surrogates ranked the observed pairing among derangements only | The rank is among all re-pairings (exact); the floor still comes from the derangements |
| `nullcoh_contrast` chose paired or unpaired from the group sizes | Subject IDs are read and checked; without them the design must be stated |
| Identical conditions could be reported as different (p raised from 0 or NaN to the design minimum) | An undefined test stays undefined: NaN, never flagged |
| p depended on the installed EEGLAB | One plus-one rule from `statcond`'s own resampled statistics |
| Paired bootstrap ran | Refused, with the reason |
| Rest pieces could hold task after an overlapping or cut-off block | Rest is cut only from time outside every block |
| Band power accepted malformed shuffles, unknown label codes, flat units and intervals outside the recording | Each is refused |

Unchanged for the same seed: every observed value; all phase-randomization results; the time-shift floor, 95th percentile and z. Time-shift, pseudo-pair and inter-subject p values are new by design. History lines written by 0.5.0 run as written.

Acknowledgments: Arnaud Delorme and Aneta Stefanovska are thanked for the suggestions credited above. They have not reviewed this release, and naming them does not imply their endorsement.
