function res = nullcoh(data, srate, pairs, varargin)
% NULLCOH  Magnitude-squared coherence set against a surrogate null.
%
% Usage:
%   res = nullcoh(data, srate, pairs);
%   res = nullcoh(data, srate, pairs, 'key', value, ...);
%
% Inputs:
%   data   - channels x samples (continuous) or channels x samples x trials
%            (epoched), the EEGLAB EEG.data layout; or a cell array of such
%            arrays, one per subject (same channels and sampling rate). With
%            a cell array, the observed coherence pools every subject's own
%            X-Y pair, and the default null is inter-subject surrogates.
%   srate  - sampling rate in Hz
%   pairs  - P x 2 matrix of channel indices (1-based), one pair per row
%
% Optional inputs ('key', value):
%   'band'    - [fmin fmax] in Hz, inclusive, for the band average {[8 12]}
%   'winsec'  - Welch window length in seconds {2}
%   'overlap' - fraction of the window shared by consecutive segments,
%               0 <= overlap < 1 {0.5}
%   'nsurr'   - number of surrogates {1000}; 0 returns the observed values
%               only (floors and p values are NaN, nothing is flagged)
%   'method'  - 'intersubject' (cell array of 3 or more subjects) channel Y
%                        is re-paired across subjects; the default when a
%                        cell array is given
%               'phase'  independent phase randomization of each channel;
%                        the default for a single dataset
%               'shift'  circular shift of the second channel by a random
%                        lag
%               'truncshift' truncated time-shift test (0.5.2; Harris
%                        2020): the central samples of X against Y shifted
%                        by every lag up to 'maxlag' each way, no wrap-
%                        around; p = (lags scoring at least the observed,
%                        the observed included) / (maxlag in samples + 1).
%                        Use it for slow, narrow rhythms on short records,
%                        where 'shift' and 'phase' overstate significance
%                        (see README.md). The observed value is the
%                        coherence of the central samples.
%               'pseudo' epoched data only: channel Y is re-paired across
%                        trials (no replacement)
%               {'intersubject' for a cell array, else 'phase'}
%
%               The null set (0.5.1). 'pseudo' and 'intersubject' rank the
%               observed pairing among ALL re-pairings of the trials or
%               subjects (every permutation, the observed one included),
%               and 'shift' ranks the observed alignment among ALL circular
%               lags (0 to one sample short of the record). Ranking within
%               the whole set is what makes the p value valid: lags close to
%               each other give nearly the same surrogate, so a rank among
%               the far lags alone calls noise significant on short records
%               (about one record in five at three windows). The floor, 95th
%               percentile and z still come from fully broken pairing, as
%               before: re-pairings in which no trial or subject keeps its
%               own partner (derangements), and lags of at least one window.
%               When the whole null set numbers no more than nsurr it is
%               enumerated once: res.exact is true and the same arrangement
%               is never counted twice. res.n_distinct is the size of the
%               null set and res.min_p the smallest p it can give; when
%               res.min_p is not below alpha nothing can be flagged and the
%               floor is descriptive only.
%   'seed'    - integer seed for reproducibility; [] for unseeded {1}
%   'labels'  - cell array of channel labels {'ch1','ch2',...}
%   'correction' - multiple-comparison correction: 'fdr' (Benjamini-
%               Hochberg), 'bonferroni' or 'none' {'fdr'}. Applied to the
%               per-frequency p values across every bin above 0 Hz within
%               each pair, and to the band p values across pairs. Raw and
%               corrected p values are both returned.
%   'alpha'   - level for the per-frequency significance flags {0.05}
%   'scale'   - 'unit' scales each subject's channel to unit variance
%               before the subjects are pooled; 'none' pools them as
%               recorded {'unit' for 'intersubject', else 'none'}. Pooled
%               spectra weight each subject by its power, so with subjects
%               of unequal amplitude the unscaled inter-subject test calls
%               noise significant (0.5.2). Single datasets are unaffected.
%   'maxlag'  - 'truncshift' only: largest shift each way, in seconds
%               {a quarter of the record}
%
% Output:
%   res - structure; see README.md for every field. The band results per
%         pair are res.obs_band (observed), res.floor_band (surrogate mean),
%         res.p95_band (surrogate 95th percentile), res.corrected_band
%         (observed minus floor), res.z_band and res.p_band
%         (empirical, (k+1)/(N+1)), with res.p_band_corr corrected across
%         pairs. Per frequency: res.p_spec (raw), res.p_spec_corr
%         (corrected across frequencies) and res.sig_spec (p_spec_corr <
%         alpha). nullcoh_plot(res) draws the observed spectrum against
%         the floor and the 95th percentile.
%
%         The imaginary part of coherency (Nolte et al., 2004) is tested
%         against the same surrogates and returned beside the coherence:
%         res.icoh_spec (signed, per pair and frequency, from X times the
%         conjugate of Y; the sign flips when the channels are swapped and
%         does not by itself show which channel leads), and for its
%         absolute value
%         res.icoh_band, res.icoh_floor_band, res.icoh_p95_band,
%         res.icoh_corrected_band, res.icoh_z_band, res.icoh_p_band,
%         res.icoh_p_band_corr, res.icoh_floor_spec, res.icoh_p95_spec,
%         res.icoh_p_spec, res.icoh_p_spec_corr and res.icoh_sig_spec.
%         Same-instant mixing of independent sources (volume conduction,
%         a shared reference) raises coherence and adds nothing to the
%         imaginary part on average, so a pair that clears the coherence
%         floor and not the imaginary one shows no sign of lagged coupling.
%         A value above its floor does not identify interacting brain
%         areas or a direction (see README.md).
%
% Input checks (0.5.1): the data must be real and finite (no NaN or Inf),
% a pair must name two different channels, at least two Welch segments must
% fit (one segment always gives coherence 1), and the band must lie between
% 0 and the Nyquist frequency. A frequency bin where either channel has no
% power has no defined coherence: it is returned as NaN, is not tested and
% is never flagged; a band holding such a bin is refused.
%
% Coherence is computed directly with fft and a symmetric Hann window
% (no Signal Processing Toolbox). This file mirrors nullbaseline.py step
% for step. It has been run in GNU Octave 8.4 against the Python twin
% (see README.md), and 0.5.1 was run in MATLAB R2026b.
%
% Version 0.5.2.
%
% Copyright (c) 2026 Jason Almasy. BSD-3-Clause license (see LICENSE).

if nargin < 3
    help nullcoh;
    error('nullcoh: data, srate and pairs are required');
end

% ---- options
opt = struct('band', [8 12], 'winsec', 2, 'overlap', 0.5, 'nsurr', 1000, ...
             'method', '', 'seed', 1, 'labels', {{}}, ...
             'correction', 'fdr', 'alpha', 0.05, 'scale', '', 'maxlag', []);
if mod(numel(varargin), 2) ~= 0
    error('nullcoh: optional inputs must be key, value pairs');
end
for k = 1:2:numel(varargin)
    key = lower(varargin{k});
    if ~isfield(opt, key)
        error('nullcoh: unknown option ''%s''', varargin{k});
    end
    opt.(key) = varargin{k+1};
end

multi = iscell(data);
if multi
    nsubj = numel(data);
    if nsubj < 2
        error('nullcoh: a cell array of datasets needs at least two subjects');
    end
    nch = zeros(1, nsubj); ns = zeros(1, nsubj); nt = zeros(1, nsubj);
    for k = 1:nsubj
        if ndims(data{k}) > 3
            error('nullcoh: each dataset must be channels x samples [x trials]');
        end
        check_data(data{k}, sprintf('dataset %d', k));
        nch(k) = size(data{k}, 1); ns(k) = size(data{k}, 2); nt(k) = size(data{k}, 3);
    end
    if any(nch ~= nch(1))
        error('nullcoh: all datasets must have the same channels');
    end
    subjects = cell(1, nsubj);
    for k = 1:nsubj      % trim to the shortest record and the fewest trials
        subjects{k} = double(data{k}(:, 1:min(ns), 1:min(nt)));
    end
    data = cat(3, subjects{:});              % trials pooled by subject
else
    nsubj = 1;
    if ndims(data) > 3
        error('nullcoh: data must be channels x samples [x trials]');
    end
    check_data(data, 'data');
    data = double(data);
end
if ~is_pos_scalar(srate)
    error('nullcoh: srate must be a positive, finite number');
end
if ~is_pos_scalar(opt.winsec)
    error('nullcoh: winsec must be a positive, finite number of seconds');
end
if ~isnumeric(opt.overlap) || ~isscalar(opt.overlap) || ~isreal(opt.overlap) || ...
        ~(opt.overlap >= 0 && opt.overlap < 1)
    error('nullcoh: overlap must be at least 0 and below 1');
end
if ~isnumeric(opt.band) || ~isreal(opt.band) || numel(opt.band) ~= 2 || ...
        any(~isfinite(opt.band)) || opt.band(1) < 0 || opt.band(2) < opt.band(1) || ...
        opt.band(2) > srate / 2
    error('nullcoh: band must be [fmin fmax] with 0 <= fmin <= fmax <= %g Hz (the Nyquist frequency)', srate / 2);
end
if ~isnumeric(opt.nsurr) || ~isscalar(opt.nsurr) || ~isreal(opt.nsurr) || ...
        ~isfinite(opt.nsurr) || opt.nsurr < 0 || opt.nsurr ~= round(opt.nsurr)
    error('nullcoh: nsurr must be a whole number, 0 or more');
end
if ~isnumeric(opt.alpha) || ~isscalar(opt.alpha) || ~isreal(opt.alpha) || ...
        ~(opt.alpha > 0 && opt.alpha < 1)
    error('nullcoh: alpha must lie between 0 and 1');
end
if isempty(opt.method)
    if multi
        opt.method = 'intersubject';
    else
        opt.method = 'phase';
    end
end
[nchan, nsamp, ntrial] = size(data);
method = lower(opt.method);
if ~any(strcmp(method, {'phase', 'shift', 'truncshift', 'pseudo', 'intersubject'}))
    error('nullcoh: method must be ''intersubject'', ''phase'', ''shift'', ''truncshift'' or ''pseudo''');
end
% ---- per-subject scaling (0.5.2). Pooled spectra weight each subject by its
% power, so re-pairing loud with quiet subjects is not exchangeable with the
% observed pairing: with subjects of unequal amplitude the unscaled test calls
% noise significant (about one record in three at five subjects). Scaling each
% subject's channel to unit variance first restores the level.
scale = opt.scale;
if isempty(scale)
    if strcmp(method, 'intersubject')
        scale = 'unit';
    else
        scale = 'none';
    end
end
if ~ischar(scale) || ~any(strcmpi(scale, {'unit', 'none'}))
    error('nullcoh: scale must be ''unit'' or ''none''');
end
scale = lower(scale);
if multi && strcmp(scale, 'unit')
    for k = 1:nsubj
        for c = 1:nchan
            v = reshape(subjects{k}(c, :, :), [], 1);
            m = mean(v);
            sdk = sqrt(sum((v - m) .^ 2) / max(numel(v) - 1, 1));
            if ~(sdk > 16 * eps * max(abs(v)))
                error(['nullcoh: channel %d is constant in subject %d, so it cannot be scaled ' ...
                    'and has no coherence to test'], c, k);
            end
            subjects{k}(c, :, :) = (subjects{k}(c, :, :) - m) / sdk;
        end
    end
    data = cat(3, subjects{:});
end
if strcmp(method, 'intersubject')
    if ~multi
        error('nullcoh: inter-subject surrogates need a cell array of datasets, one per subject');
    end
    if nsubj < 3
        error('nullcoh: inter-subject surrogates need at least three subjects (two give a single surrogate)');
    end
end
if strcmp(method, 'pseudo') && ntrial < 2
    error('nullcoh: pseudo-pairs need epoched data with at least two trials');
end
correction = lower(opt.correction);
if ~any(strcmp(correction, {'fdr', 'bonferroni', 'none'}))
    error('nullcoh: correction must be ''fdr'', ''bonferroni'' or ''none''');
end
if ~isnumeric(pairs) || ~isreal(pairs) || isempty(pairs) || ndims(pairs) > 2 || size(pairs, 2) ~= 2
    error('nullcoh: pairs must be a P x 2 matrix');
end
if any(~isfinite(pairs(:))) || any(pairs(:) ~= round(pairs(:)))
    error('nullcoh: pairs must hold whole channel indices');
end
if any(pairs(:) < 1) || any(pairs(:) > nchan)
    error('nullcoh: channel index out of range');
end
if any(pairs(:, 1) == pairs(:, 2))
    error('nullcoh: a pair names the same channel twice; coherence of a channel with itself is 1 and cannot be tested');
end
labels = opt.labels;
if isempty(labels)
    labels = cell(1, nchan);
    for k = 1:nchan
        labels{k} = sprintf('ch%d', k);
    end
end

nwin = round(opt.winsec * srate);
noverlap = round(opt.overlap * nwin);
if nwin < 4
    error('nullcoh: the window holds fewer than 4 samples; lengthen winsec');
end
if nwin - noverlap < 1
    error('nullcoh: overlap must be smaller than the window');
end
if nsamp < nwin
    error('nullcoh: window is longer than the data (or the epoch)');
end
nseg_all = (floor((nsamp - nwin) / (nwin - noverlap)) + 1) * ntrial;
if nseg_all < 2
    error(['nullcoh: only one Welch segment fits the data. Coherence of a single segment is 1 ' ...
        'whatever the signals, so nothing can be tested: shorten the window or use a longer recording']);
end
nsurr = opt.nsurr;
if ~isempty(opt.seed) && nsurr > 0
    try
        rng(opt.seed, 'twister');
    catch
        rand('twister', opt.seed); %#ok<RAND>
    end
end

% ---- the null set (0.5.1). n_distinct is how many different arrangements
% the method can produce besides the observed one. When that is no more than
% nsurr, each is used exactly once (exact); otherwise nsurr are drawn.
exact = false;
n_distinct = Inf;
null_set = 'random phases (continuous null set)';
perms_is = [];
lag_set = [];
switch method
    case 'intersubject'
        n_distinct = count_repairings(nsubj);
        null_set = 'all re-pairings of the subjects';
        if nsurr > 0
            if n_distinct <= nsurr
                perms_is = all_repairings(nsubj);    % the whole null, no sampling
                nsurr = size(perms_is, 1);
                exact = true;
            else
                perms_is = zeros(nsurr, nsubj);
                for s = 1:nsurr
                    perms_is(s, :) = random_order(nsubj);
                end
            end
        end
    case 'pseudo'
        n_distinct = count_repairings(ntrial);
        null_set = 'all re-pairings of the trials';
        if nsurr > 0 && n_distinct <= nsurr
            perms_is = all_repairings(ntrial);
            nsurr = size(perms_is, 1);
            exact = true;
        end
    case 'shift'
        if nsamp < 2 * nwin
            error('nullcoh: circular shift needs at least two windows of data per channel (per trial when epoched)');
        end
        n_distinct = nsamp ^ ntrial - 1;     % every circular lag but the observed alignment
        null_set = 'all circular shifts';
        if nsurr > 0 && n_distinct <= nsurr
            lag_set = all_lags(nsamp, ntrial);
            lag_set = lag_set(2:end, :);     % row 1 is the observed alignment (no shift)
            nsurr = size(lag_set, 1);
            exact = true;
        end
    case 'truncshift'
        % Truncated time-shift test (Harris 2020): the central nsamp - 2r
        % samples of X are compared with Y shifted by every lag s = -r..r
        % inside the record, with no wrap-around. p = (number of lags, the
        % observed one included, scoring at least as high) / (r + 1).
        if isempty(opt.maxlag)
            r = floor(nsamp / 4);
        else
            if ~is_pos_scalar(opt.maxlag)
                error('nullcoh: maxlag must be a positive number of seconds');
            end
            r = round(opt.maxlag * srate);
        end
        if r < 1
            error('nullcoh: maxlag is shorter than one sample; the truncated shift test needs at least one lag each way');
        end
        if nsamp - 2 * r < nwin
            error(['nullcoh: the truncated shift test compares the central %d samples, fewer than one ' ...
                'window (%d); shorten maxlag or the window, or use a longer recording'], nsamp - 2 * r, nwin);
        end
        if (floor((nsamp - 2 * r - nwin) / (nwin - noverlap)) + 1) * ntrial < 2
            error(['nullcoh: only one Welch segment fits the central %d samples the truncated shift test ' ...
                'compares; shorten maxlag or the window, or use a longer recording'], nsamp - 2 * r);
        end
        n_distinct = 2 * r;
        null_set = sprintf('truncated shifts of -%d to %d samples, no wrap-around (Harris 2020)', r, r);
        if nsurr > 0
            nsurr = 2 * r;
            exact = true;
        end
end
if strcmp(method, 'truncshift')
    maxlag = r;
    pden = r + 1;
else
    maxlag = NaN;
    pden = nsurr + 1;
end
npair = size(pairs, 1);
floor_lags = [];
rank_lags = [];
if strcmp(method, 'shift') && ~exact && nsurr > 0
    % Two sets of draws. The floor set: lags of at least one window, drawn
    % exactly as in 0.5.0 (the same seed gives the same floor). The rank
    % set: every circular lag equally likely, the set the p value ranks in.
    floor_lags = zeros(npair, nsurr, ntrial);
    for p = 1:npair
        for s = 1:nsurr
            for t = 1:ntrial
                floor_lags(p, s, t) = circshift_lag(nsamp, nwin);
            end
        end
    end
    rank_lags = floor(rand(npair, nsurr, ntrial) * nsamp);
end
if nsurr > 0
    min_p = 1 / pden;
    if min_p >= opt.alpha
        warning('nullcoh:minp', ['nullcoh: the null set has %d arrangement(s), so the smallest p is %.3g ' ...
            'and nothing can pass alpha %.3g. The floor is descriptive only; more trials, subjects or data are needed for a test.'], ...
            nsurr, min_p, opt.alpha);
    end
else
    min_p = NaN;
end
tol = 1e-12;                             % a surrogate equal to the observed value counts as a tie

band = opt.band;
res = struct();
for p = 1:npair
    x = reshape(data(pairs(p, 1), :, :), nsamp, ntrial);
    y = reshape(data(pairs(p, 2), :, :), nsamp, ntrial);
    if strcmp(method, 'truncshift')
        x = x(r+1:nsamp-r, :);               % the test compares the central samples only
        [freqs, obs_spec, K, obs_cohy] = welch_coh(x, y(r+1:nsamp-r, :), srate, nwin, noverlap);
    else
        [freqs, obs_spec, K, obs_cohy] = welch_coh(x, y, srate, nwin, noverlap);
    end
    obs_icoh = abs(imag(obs_cohy));
    inband = freqs >= band(1) & freqs <= band(2);
    if ~any(inband)
        error('nullcoh: no frequency bins inside the band; widen the band or lengthen the window');
    end
    if any(~isfinite(obs_spec(inband)))
        error(['nullcoh: channel %d or %d has no power at a frequency inside the band (a flat or ' ...
            'disconnected channel), so coherence is undefined there'], pairs(p, 1), pairs(p, 2));
    end
    if p == 1
        nfreq = numel(freqs);
        res.freqs = freqs;
        res.band = band;
        res.inband = inband;
        res.pairs = pairs;
        res.pairlabels = cell(npair, 1);
        res.method = method;
        res.nsurr = nsurr;
        res.seed = opt.seed;
        res.srate = srate;
        res.nsubjects = nsubj;
        res.exact = exact;
        res.min_p = min_p;
        res.n_distinct = n_distinct;
        res.null_set = null_set;
        res.version = '0.5.2';
        res.scale = scale;
        res.maxlag = maxlag;
        res.winsec = opt.winsec;
        res.overlap = opt.overlap;
        res.nwin = nwin;
        res.noverlap = noverlap;
        res.nsegments = K;
        res.obs_spec = zeros(npair, nfreq);
        res.floor_spec = zeros(npair, nfreq);
        res.p95_spec = zeros(npair, nfreq);
        res.obs_band = zeros(npair, 1);
        res.floor_band = zeros(npair, 1);
        res.p95_band = zeros(npair, 1);
        res.corrected_band = zeros(npair, 1);
        res.z_band = zeros(npair, 1);
        res.p_band = zeros(npair, 1);
        res.surr_band = zeros(npair, nsurr);
        res.surr_is_derangement = true(npair, nsurr);
        res.correction = correction;
        res.alpha = opt.alpha;
        res.p_spec = NaN(npair, nfreq);
        res.p_spec_corr = NaN(npair, nfreq);
        res.sig_spec = false(npair, nfreq);
        res.icoh_spec = zeros(npair, nfreq);
        res.icoh_floor_spec = zeros(npair, nfreq);
        res.icoh_p95_spec = zeros(npair, nfreq);
        res.icoh_band = zeros(npair, 1);
        res.icoh_floor_band = zeros(npair, 1);
        res.icoh_p95_band = zeros(npair, 1);
        res.icoh_corrected_band = zeros(npair, 1);
        res.icoh_z_band = zeros(npair, 1);
        res.icoh_p_band = zeros(npair, 1);
        res.icoh_surr_band = zeros(npair, nsurr);
        res.icoh_p_spec = NaN(npair, nfreq);
        res.icoh_p_spec_corr = NaN(npair, nfreq);
        res.icoh_sig_spec = false(npair, nfreq);
    end
    res.pairlabels{p} = sprintf('%s-%s', labels{pairs(p, 1)}, labels{pairs(p, 2)});
    res.obs_spec(p, :) = obs_spec(:)';
    res.icoh_spec(p, :) = imag(obs_cohy(:))';
    obs = mean(obs_spec(inband));
    iobs = mean(obs_icoh(inband));
    res.obs_band(p) = obs;
    res.icoh_band(p) = iobs;
    if nsurr == 0
        % observed values only: no floor, no p, nothing flagged
        res.floor_spec(p, :) = NaN;  res.p95_spec(p, :) = NaN;
        res.floor_band(p) = NaN;     res.p95_band(p) = NaN;
        res.corrected_band(p) = NaN; res.z_band(p) = NaN;  res.p_band(p) = NaN;
        res.icoh_floor_spec(p, :) = NaN;  res.icoh_p95_spec(p, :) = NaN;
        res.icoh_floor_band(p) = NaN;     res.icoh_p95_band(p) = NaN;
        res.icoh_corrected_band(p) = NaN; res.icoh_z_band(p) = NaN;  res.icoh_p_band(p) = NaN;
        continue
    end
    surr_spec = zeros(nsurr, numel(freqs));
    surr_icoh = zeros(nsurr, numel(freqs));
    fl = true(nsurr, 1);     % rank surrogates with fully broken pairing (derangements, far lags)
    fspec = [];              % floor surrogates when they are a separate set of draws
    ficoh = [];
    switch method
        case 'intersubject'
            ysubj = cell(1, nsubj);
            for k = 1:nsubj
                ysubj{k} = reshape(subjects{k}(pairs(p, 2), :, :), nsamp, ntrial / nsubj);
            end
            for s = 1:nsurr
                ys = cat(2, ysubj{perms_is(s, :)});   % subject k gets Y of subject perm(k)
                [~, c, ~, cy] = welch_coh(x, ys, srate, nwin, noverlap);
                surr_spec(s, :) = c(:)';
                surr_icoh(s, :) = abs(imag(cy(:)))';
            end
            fl = all(bsxfun(@ne, perms_is, 1:nsubj), 2);
        case 'pseudo'
            if exact
                P = perms_is;
            else
                P = zeros(nsurr, ntrial);
                for s = 1:nsurr
                    P(s, :) = random_order(ntrial);
                end
            end
            for s = 1:nsurr
                [~, c, ~, cy] = welch_coh(x, y(:, P(s, :)), srate, nwin, noverlap);
                surr_spec(s, :) = c(:)';
                surr_icoh(s, :) = abs(imag(cy(:)))';
            end
            fl = all(bsxfun(@ne, P, 1:ntrial), 2);
        case 'shift'
            if exact
                L = lag_set;
            else
                L = reshape(rank_lags(p, :, :), nsurr, ntrial);
                FL = reshape(floor_lags(p, :, :), nsurr, ntrial);
                fspec = zeros(nsurr, numel(freqs));
                ficoh = zeros(nsurr, numel(freqs));
                for s = 1:nsurr
                    ys = zeros(size(y));
                    for t = 1:ntrial
                        ys(:, t) = circshift(y(:, t), FL(s, t));
                    end
                    [~, c, ~, cy] = welch_coh(x, ys, srate, nwin, noverlap);
                    fspec(s, :) = c(:)';
                    ficoh(s, :) = abs(imag(cy(:)))';
                end
            end
            for s = 1:nsurr
                ys = zeros(size(y));
                for t = 1:ntrial
                    ys(:, t) = circshift(y(:, t), L(s, t));
                end
                [~, c, ~, cy] = welch_coh(x, ys, srate, nwin, noverlap);
                surr_spec(s, :) = c(:)';
                surr_icoh(s, :) = abs(imag(cy(:)))';
            end
            fl = all(L >= nwin & L <= nsamp - nwin, 2);   % shifted by at least one window
        case 'truncshift'
            lags = [-r:-1, 1:r];
            for s = 1:nsurr
                ys = y(r+1+lags(s):nsamp-r+lags(s), :);
                [~, c, ~, cy] = welch_coh(x, ys, srate, nwin, noverlap);
                surr_spec(s, :) = c(:)';
                surr_icoh(s, :) = abs(imag(cy(:)))';
            end
            fl = abs(lags(:)) >= nwin;       % floor from lags of at least one window
        otherwise      % phase
            for s = 1:nsurr
                [xs, ys] = make_surrogate(x, y, method, nwin);
                [~, c, ~, cy] = welch_coh(xs, ys, srate, nwin, noverlap);
                surr_spec(s, :) = c(:)';
                surr_icoh(s, :) = abs(imag(cy(:)))';
            end
    end
    res.surr_is_derangement(p, :) = fl(:)';
    if isempty(fspec)
        if ~any(fl)
            fl = true(nsurr, 1);     % none among the draws: describe with all of them
        end
        fspec = surr_spec(fl, :);
        ficoh = surr_icoh(fl, :);
    end
    surr = mean(surr_spec(:, inband), 2);
    fband = mean(fspec(:, inband), 2);
    undef = any(~isfinite(surr)) || any(~isfinite(fband));
    if undef
        warning('nullcoh:undefinedsurrogates', ['nullcoh: pair %d-%d, %d of %d surrogates have no ' ...
            'defined band coherence (a channel has no power in a surrogate''s analysed samples); the ' ...
            'band floor, z and p for this pair are left undefined (NaN) rather than counting those ' ...
            'surrogates as below the observed value'], pairs(p, 1), pairs(p, 2), sum(~isfinite(surr)), nsurr);
    end
    mu = mean(fband);
    if numel(fband) > 1
        sd = std(fband);         % N-1 normalization, as Python ddof=1
    else
        sd = 0;
    end
    res.floor_spec(p, :) = mean(fspec, 1);
    res.p95_spec(p, :) = percentile(fspec, 95);
    res.floor_band(p) = mu;
    res.p95_band(p) = percentile(fband, 95);
    res.corrected_band(p) = obs - mu;
    if sd > 0
        res.z_band(p) = (obs - mu) / sd;
    else
        res.z_band(p) = NaN;
    end
    res.p_band(p) = min(1, (sum(surr >= obs - tol) + 1) / pden);
    res.surr_band(p, :) = surr(:)';
    if undef
        res.floor_band(p) = NaN; res.p95_band(p) = NaN; res.corrected_band(p) = NaN;
        res.z_band(p) = NaN;     res.p_band(p) = NaN;
    end
    % every bin above 0 Hz with a defined coherence is one test
    fam = freqs(:)' > 0 & isfinite(obs_spec(:)') & all(isfinite(surr_spec), 1);
    pf = min(1, (sum(bsxfun(@ge, surr_spec, obs_spec(:)' - tol), 1) + 1) / pden);
    pf(~fam) = NaN;
    res.p_spec(p, :) = pf;
    res.p_spec_corr(p, fam) = adjust_p(pf(fam), correction);
    res.sig_spec(p, fam) = res.p_spec_corr(p, fam) < opt.alpha;

    % ---- imaginary part of coherency, absolute value, same surrogates
    isurr = mean(surr_icoh(:, inband), 2);
    ifband = mean(ficoh(:, inband), 2);
    imu = mean(ifband);
    if numel(ifband) > 1
        isd = std(ifband);
    else
        isd = 0;
    end
    res.icoh_floor_spec(p, :) = mean(ficoh, 1);
    res.icoh_p95_spec(p, :) = percentile(ficoh, 95);
    res.icoh_floor_band(p) = imu;
    res.icoh_p95_band(p) = percentile(ifband, 95);
    res.icoh_corrected_band(p) = iobs - imu;
    if isd > 0
        res.icoh_z_band(p) = (iobs - imu) / isd;
    else
        res.icoh_z_band(p) = NaN;
    end
    res.icoh_p_band(p) = min(1, (sum(isurr >= iobs - tol) + 1) / pden);
    res.icoh_surr_band(p, :) = isurr(:)';
    if undef
        res.icoh_floor_band(p) = NaN; res.icoh_p95_band(p) = NaN; res.icoh_corrected_band(p) = NaN;
        res.icoh_z_band(p) = NaN;     res.icoh_p_band(p) = NaN;
    end
    pfi = min(1, (sum(bsxfun(@ge, surr_icoh, obs_icoh(:)' - tol), 1) + 1) / pden);
    pfi(~fam) = NaN;
    res.icoh_p_spec(p, :) = pfi;
    res.icoh_p_spec_corr(p, fam) = adjust_p(pfi(fam), correction);
    res.icoh_sig_spec(p, fam) = res.icoh_p_spec_corr(p, fam) < opt.alpha;
end
if nsurr == 0
    res.p_band_corr = NaN(npair, 1);
    res.icoh_p_band_corr = NaN(npair, 1);
else
    res.p_band_corr = adjust_finite(res.p_band, correction);
    res.icoh_p_band_corr = adjust_finite(res.icoh_p_band, correction);
end
end

% =========================================================================
function check_data(d, name)
% Real, finite numbers only: a NaN compares false with everything, so an
% undefined spectrum would otherwise count as beating every surrogate.
if ~(isnumeric(d) || islogical(d)) || isempty(d)
    error('nullcoh: %s must be a non-empty numeric array', name);
end
if ~isreal(d)
    error('nullcoh: %s is complex; give real-valued recordings', name);
end
if any(~isfinite(d(:)))
    error(['nullcoh: %s contains NaN or Inf (%d value(s)). Coherence is undefined with missing ' ...
        'samples: remove or interpolate them first'], name, sum(~isfinite(d(:))));
end
end

% =========================================================================
function ok = is_pos_scalar(v)
ok = isnumeric(v) && isscalar(v) && isreal(v) && isfinite(v) && v > 0;
end

% =========================================================================
function n = count_repairings(k)
% Number of orders of k units other than the observed one: k! - 1.
if k > 12
    n = Inf;
else
    n = prod(1:k) - 1;
end
end

% =========================================================================
function P = all_repairings(k)
% Every order of 1:k except the observed one, one per row.
P = perms(1:k);
P = P(any(bsxfun(@ne, P, 1:k), 2), :);
end

% =========================================================================
function perm = random_order(k)
% One order of 1:k, every order equally likely (the observed one included;
% drawing it counts against the observed value, which keeps the p valid).
[~, perm] = sort(rand(1, k));
end

% =========================================================================
function L = all_lags(nlag, ntrial)
% Every combination of lags 0:nlag-1 across trials, one combination per row.
n = nlag ^ ntrial;
L = zeros(n, ntrial);
for t = 1:ntrial
    L(:, t) = mod(floor((0:n-1)' / nlag ^ (t - 1)), nlag);
end
end

% =========================================================================
function q = adjust_p(p, correction)
% Multiple-comparison adjusted p values for a row vector, same order.
% 'fdr': Benjamini-Hochberg step-up, q_(i) = min over j >= i of m p_(j) / j,
% capped at 1. 'bonferroni': min(1, m p). 'none': unchanged.
m = numel(p);
switch correction
    case 'none'
        q = p;
    case 'bonferroni'
        q = min(1, m * p);
    otherwise
        [ps, order] = sort(p);
        qs = ps .* m ./ (1:m);
        for k = m-1:-1:1
            qs(k) = min(qs(k), qs(k+1));
        end
        q = zeros(1, m);
        q(order) = min(1, qs);
end
end

% =========================================================================
function w = hann_window(nwin)
% Symmetric Hann window, same values as hann(nwin).
if nwin == 1
    w = 1;
    return
end
n = (0:nwin-1)';
w = 0.5 - 0.5 * cos(2 * pi * n / (nwin - 1));
end

% =========================================================================
function [freqs, coh, K, cohy] = welch_coh(x, y, srate, nwin, noverlap)
% Welch magnitude-squared coherence. x, y are samples x trials; segments
% are taken within each trial and pooled. Each segment: mean removed,
% Hann window, fft. coh = |Sxy|^2 ./ (Sxx .* Syy), summed over K segments.
% cohy is the complex coherency Sxy ./ sqrt(Sxx .* Syy), with
% Sxy = sum of X .* conj(Y); its imaginary part is the imaginary coherency.
[nsamp, ntrial] = size(x);
step = nwin - noverlap;
if step < 1
    error('nullcoh: overlap must be smaller than the window');
end
if nsamp < nwin
    error('nullcoh: window is longer than the data (or the epoch)');
end
starts = 0:step:(nsamp - nwin);
nseg = numel(starts);
win = hann_window(nwin);
nfreq = floor(nwin / 2) + 1;
freqs = (0:nfreq-1)' * srate / nwin;

idx = bsxfun(@plus, (1:nwin)', starts);              % nwin x nseg
sxx = zeros(nfreq, 1);
syy = zeros(nfreq, 1);
sxy = zeros(nfreq, 1);
for t = 1:ntrial
    xt = x(:, t);
    yt = y(:, t);
    segx = xt(idx);
    segy = yt(idx);
    rx = segx; ry = segy;
    segx = bsxfun(@minus, segx, mean(segx, 1));
    segy = bsxfun(@minus, segy, mean(segy, 1));
    % 0.5.1: a constant segment is exactly flat, not rounding residue
    segx(:, max(abs(segx), [], 1) <= 16 * eps * max(abs(rx), [], 1)) = 0;
    segy(:, max(abs(segy), [], 1) <= 16 * eps * max(abs(ry), [], 1)) = 0;
    fx = fft(bsxfun(@times, segx, win), [], 1);
    fy = fft(bsxfun(@times, segy, win), [], 1);
    fx = fx(1:nfreq, :);
    fy = fy(1:nfreq, :);
    sxx = sxx + sum(abs(fx).^2, 2);
    syy = syy + sum(abs(fy).^2, 2);
    sxy = sxy + sum(fx .* conj(fy), 2);
end
den = sxx .* syy;
den(~(den > 0)) = NaN;       % no power in a channel: coherence undefined, never a finite value
coh = abs(sxy).^2 ./ den;
cohy = sxy ./ sqrt(den);
K = nseg * ntrial;
end

% =========================================================================
function q = adjust_finite(p, correction)
% adjust_p over the defined p values only; NaN stays NaN and is not counted
% in the family (0.5.1)
q = NaN(numel(p), 1);
ok = isfinite(p(:));
if any(ok)
    q(ok) = reshape(adjust_p(reshape(p(ok), 1, []), correction), [], 1);
end
end

% =========================================================================
function xs = phase_randomize(x)
% Phase-randomized copy of a real column vector. FFT amplitudes are kept
% (power spectrum preserved); positive-frequency phases are replaced by
% uniform random phases and mirrored so the result is real. DC and (for
% even length) Nyquist are left untouched.
n = numel(x);
X = fft(x(:));
nh = floor((n - 1) / 2);
ph = 2 * pi * rand(nh, 1);
X(2:nh+1) = abs(X(2:nh+1)) .* exp(1i * ph);
X(n-nh+1:n) = conj(flipud(X(2:nh+1)));
xs = real(ifft(X));
end

% =========================================================================
function lag = circshift_lag(nsamp, nwin)
% Random integer lag, uniform on [nwin, nsamp - nwin].
if nsamp < 2 * nwin
    error('nullcoh: circular shift needs at least two windows of data per channel (per trial when epoched)');
end
u = rand;
lag = nwin + floor(u * (nsamp - 2 * nwin + 1));
end

% =========================================================================
function [xs, ys] = make_surrogate(x, y, method, nwin) %#ok<INUSD>
% One phase-randomized surrogate pair for samples x trials arrays. (Shift
% and re-pairing surrogates are built in the main loop.)
ntrial = size(x, 2);
xs = zeros(size(x));
ys = zeros(size(y));
switch method
    case 'phase'
        for t = 1:ntrial
            xs(:, t) = phase_randomize(x(:, t));
            ys(:, t) = phase_randomize(y(:, t));
        end
    otherwise
        error('nullcoh: unknown surrogate method ''%s''', method);
end
end

% =========================================================================
function v = percentile(a, q)
% Percentile along dimension 1 with linear interpolation between order
% statistics: h = (N-1)*q/100, the numpy 'linear' rule. Written out so
% MATLAB, Octave and Python agree (MATLAB's prctile uses another rule).
s = sort(a, 1);
n = size(s, 1);
h = (n - 1) * q / 100;
lo = floor(h);
hi = min(lo + 1, n - 1);
v = s(lo + 1, :) + (h - lo) * (s(hi + 1, :) - s(lo + 1, :));
end
