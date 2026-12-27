# Null-baseline coherence for EEG

Coherence between two signals never reads zero, even when nothing links them. The floor comes from the estimator itself, and it moves with window length and the number of averaged segments, so the same recording can score differently under two settings. This tool scores each coherence value against surrogate data run through the identical pipeline, and reports the observed value, the surrogate floor, the 95th percentile of the surrogates, the floor-corrected value, a z-score and an empirical p-value, raw and corrected for testing many frequencies and pairs at once. It plots each pair's coherence spectrum against the floor and the 95th percentile, and runs a whole folder of recordings in one call.

Four surrogate methods are included:

- **Inter-subject (default with three or more subjects):** one subject's signal is paired with another subject's who was never recorded with them. Coherence that survives this pairing is shared by everyone (task, stimulus, setup), not coupling inside a person.
- **Phase randomization:** each channel keeps its own power spectrum, and the phase relation between channels is destroyed.
- **Circular time shift:** one channel is shifted by a random lag of at least one window.
- **Pseudo-pairs (epoched data):** channel X from one trial is paired with channel Y from a different trial.

Since 0.4.0 the plugin also tests band power between two conditions (condition A against B, or blocks against rest) by shuffling the condition labels across trials or blocks, with the p values corrected across every channel and frequency tested. A lab can run it on its own recordings to check a claimed power difference against a null built from those same recordings.

Since 0.5.0 every coherence value comes with the imaginary part of coherency, tested against the same surrogates. The surrogate floor does not correct for volume conduction, and the imaginary part is the simple complement: it ignores signal that reaches two electrodes at the same instant. For comparing coherence between two conditions across subjects, `nullcoh_contrast` collects the values and calls EEGLAB's own `statcond`, then corrects across pairs and bands. For larger group designs use EEGLAB's STUDY statistics or LIMO.

## Install

In EEGLAB, copy the `nullbaseline` folder into EEGLAB's `plugins` folder and restart EEGLAB. Two items appear under **Tools**: **Null-baseline coherence (surrogates)** and **Null-baseline band power (label permutation)**. Start with `nullbaseline/quickstart_nullcoh.m`.

Documentation: https://jasonalmasy.github.io/eeglab-nullbaseline/

## Contents

- `nullbaseline/`: the EEGLAB plugin (MATLAB). `nullcoh` and `pop_nullcoh` (coherence against surrogates), `nullpow` and `pop_nullpow` (band power by label permutation), `nullcoh_contrast` (across-subject contrast through EEGLAB's `statcond`), batch, plot and report helpers. See `nullbaseline/README.md`.
- `docs/`: the documentation page.

## Status

Version 0.5.2 adds per-subject scaling for inter-subject surrogates, the truncated time-shift test (`'method', 'truncshift'`) and settings columns in the batch files to 0.5.1, a correctness release after an independent review of 0.5.0; see `CHANGELOG.md`. It was run inside EEGLAB 2026.1.0 in MATLAB R2026b and in GNU Octave 8.4.

## Citation

If you use this software, please cite it (see `CITATION.cff`) and the methods paper:

Almasy, J. A. (2026). Conditioning Destroys the Evidence It Protects: Null Construction for REG and Composite Consciousness Measurements. Zenodo. https://doi.org/10.5281/zenodo.23610782

## License

BSD-3-Clause. Copyright (c) 2026 Jason Adam Almasy, Coheron Laboratory, Dixon, New Mexico.
