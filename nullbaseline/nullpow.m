function res = nullpow(data, srate, labels, varargin)
% NULLPOW  Band power, condition A against condition B, by label permutation.
%
% Phase-randomized surrogates (the coherence null in nullcoh) keep each
% channel's power spectrum, so they cannot test power. This function tests
% power against the null that fits it: the condition labels are shuffled
% among the units (trials, or blocks of a continuous recording) and the
% same statistic is recomputed for every shuffle.
%
% Usage:
%   res = nullpow(data, srate, labels);
%   res = nullpow(data, srate, labels, 'key', value, ...);
%
% Inputs:
%   data   - channels x samples x trials (epoched; each trial is one unit),
%            or channels x samples (continuous; units are the intervals in
%            labels)
%   srate  - sampling rate in Hz
%   labels - epoched data: a vector with one entry per trial, 1 for
%            condition A, 2 for condition B, 0 to leave the trial out.
%            Continuous data: an M x 3 matrix, one row per interval,
%            [start_s end_s condition] with condition 1 (A) or 2 (B);
%            for example task blocks (1) and the rest between them (2).
%
% Optional inputs ('key', value):
%   'winsec'    - Welch window in seconds {2}; shortened to the unit's
%                 length when a trial is shorter
%   'overlap'   - fraction shared by consecutive windows {0.5}
%   'freqrange' - [fmin fmax] in Hz, the frequencies tested {[1 40]}
%   'band'      - [fmin fmax] in Hz for the band summary {[8 12]}
%   'chans'     - channel indices to test {all}
%   'nperm'     - number of label shuffles {5000}. The smallest p is
%                 1/(nperm+1), so with many channels and frequencies under
%                 FDR keep nperm in the thousands. When every distinct
%                 relabeling numbers no more than nperm, all of them are
%                 used and the p values are exact.
%   'perms'     - optional nperm x nunits matrix of 1 (A) and 2 (B), the
%                 shuffles to use; overrides nperm and seed (used to check
%                 this file against the Python twin with the same shuffles).
%                 Every row must hold only 1s and 2s and keep the number of
%                 A units and of B units (0.5.1: checked, a row that does
%                 not is refused). Rows that list every relabeling exactly
%                 once give the exact test; any other rows are treated as
%                 uniform random draws, p = (k+1)/(nperm+1), never below the
%                 exact minimum, and rows repeated far more often than random
%                 draws allow are refused.
%   'seed'      - integer seed; [] for unseeded {1}
%   'labels'    - channel labels {'ch1','ch2',...}
%   'correction'- 'fdr' (Benjamini-Hochberg), 'bonferroni' or 'none'
%                 {'fdr'}. Per-frequency p values are corrected across every
%                 tested channel and frequency together; band p values across
%                 channels.
%   'alpha'     - level for the significance flags {0.05}
%
% The statistic: each unit's power spectrum is the Welch average of its
% Hann-windowed segments (mean removed), taken as 10*log10. For every
% channel and frequency, d = mean over A units minus mean over B units, in
% dB. The p value is two-sided: p = (1 + #{|d_shuffled| >= |d|}) /
% (nperm + 1). Shuffling whole units keeps the dependence inside a trial or
% a block; a continuous recording should be cut into intervals that are
% long next to the window, so neighboring intervals are close to
% independent.
%
% Input checks (0.5.1): the data must be real and finite; labels may hold
% only 1, 2 and 0 (left out); on continuous data every interval must lie
% inside the recording, with start before end; a unit with no power at a
% tested frequency (a flat channel) is refused, because its log power is
% not defined.
%
% Output fields: freqs, chans, chan_labels, n_a, n_b, unit ('trial' or
% 'interval'), mean_a_db, mean_b_db, diff_db (channels x frequencies),
% p, p_corr, sig, band, band_a_db, band_b_db, band_diff_db, p_band,
% p_band_corr, sig_band, nperm, exact, correction, alpha, seed, settings.
%
% Copyright (c) 2026 Jason Almasy. BSD-3-Clause license (see LICENSE).

if nargin < 3
    help nullpow;
    error('nullpow: data, srate and labels are required');
end

opt = struct('winsec', 2, 'overlap', 0.5, 'freqrange', [1 40], 'band', [8 12], ...
             'chans', [], 'nperm', 5000, 'perms', [], 'seed', 1, 'labels', {{}}, ...
             'correction', 'fdr', 'alpha', 0.05);
if mod(numel(varargin), 2) ~= 0
    error('nullpow: optional inputs must be key, value pairs');
end
for k = 1:2:numel(varargin)
    key = lower(varargin{k});
    if ~isfield(opt, key)
        error('nullpow: unknown option ''%s''', varargin{k});
    end
    opt.(key) = varargin{k+1};
end
correction = lower(opt.correction);
if ~any(strcmp(correction, {'fdr', 'bonferroni', 'none'}))
    error('nullpow: correction must be ''fdr'', ''bonferroni'' or ''none''');
end
if opt.overlap < 0 || opt.overlap >= 1
    error('nullpow: overlap must be at least 0 and below 1');
end

if ~(isnumeric(data) || islogical(data)) || isempty(data) || ndims(data) > 3
    error('nullpow: data must be a non-empty numeric array, channels x samples [x trials]');
end
if ~isreal(data)
    error('nullpow: data is complex; give real-valued recordings');
end
if any(~isfinite(data(:)))
    error(['nullpow: data contains NaN or Inf (%d value(s)). Power is undefined with missing ' ...
        'samples: remove or interpolate them first'], sum(~isfinite(data(:))));
end
if ~isnumeric(srate) || ~isscalar(srate) || ~isreal(srate) || ~isfinite(srate) || srate <= 0
    error('nullpow: srate must be a positive, finite number');
end
if ~isnumeric(opt.winsec) || ~isscalar(opt.winsec) || ~isfinite(opt.winsec) || opt.winsec <= 0
    error('nullpow: winsec must be a positive, finite number of seconds');
end
if ~isnumeric(opt.nperm) || ~isscalar(opt.nperm) || ~isfinite(opt.nperm) || ...
        opt.nperm < 1 || opt.nperm ~= round(opt.nperm)
    error('nullpow: nperm must be a whole number, 1 or more');
end
if ~isnumeric(opt.alpha) || ~isscalar(opt.alpha) || ~(opt.alpha > 0 && opt.alpha < 1)
    error('nullpow: alpha must lie between 0 and 1');
end
if ~isnumeric(labels) || ~isreal(labels) || isempty(labels) || any(~isfinite(labels(:)))
    error('nullpow: labels must be numeric and finite');
end
data = double(data);
[nchan, nsamp, ntrial] = size(data);
if isempty(opt.chans)
    chans = 1:nchan;
else
    chans = opt.chans(:)';
end
if any(chans < 1) || any(chans > nchan) || any(chans ~= round(chans))
    error('nullpow: chans must be channel indices between 1 and %d', nchan);
end

% ---- the units and their conditions
if ntrial > 1
    unit = 'trial';
    lab = labels(:)';
    if numel(lab) ~= ntrial
        error('nullpow: epoched data needs one label per trial (%d)', ntrial);
    end
    if any(lab ~= 0 & lab ~= 1 & lab ~= 2)
        error('nullpow: trial labels must be 1 (A), 2 (B) or 0 (left out); found other values');
    end
    keep = find(lab == 1 | lab == 2);
    cond = lab(keep);
    segs = cell(1, numel(keep));
    for u = 1:numel(keep)
        segs{u} = data(chans, :, keep(u));
    end
    % 0.5.1: the same recording given twice is one observation, not two
    for u = 2:numel(keep)
        for v = 1:u-1
            if isequal(segs{u}, segs{v})
                error(['nullpow: trials %d and %d hold identical data; the same recording counted ' ...
                    'twice would be taken as two independent units'], keep(v), keep(u));
            end
        end
    end
else
    unit = 'interval';
    if size(labels, 2) ~= 3
        error('nullpow: continuous data needs labels as an M x 3 matrix [start_s end_s condition]');
    end
    if any(labels(:, 3) ~= 0 & labels(:, 3) ~= 1 & labels(:, 3) ~= 2)
        error('nullpow: the condition column must hold 1 (A), 2 (B) or 0 (left out); found other values');
    end
    keep = find(labels(:, 3) == 1 | labels(:, 3) == 2)';
    cond = labels(keep, 3)';
    segs = cell(1, numel(keep));
    spans = zeros(numel(keep), 3);
    dur = nsamp / srate;
    for u = 1:numel(keep)
        t0 = labels(keep(u), 1); t1 = labels(keep(u), 2);
        if t0 < 0 || t1 > dur + 0.5 / srate || t1 <= t0
            error(['nullpow: interval %d runs from %g to %g s, outside the recording (0 to %g s) or ' ...
                'with its end before its start; intervals are no longer clipped'], keep(u), t0, t1, dur);
        end
        a = floor(t0 * srate) + 1;
        b = min(nsamp, floor(t1 * srate));
        segs{u} = data(chans, a:b);
        spans(u, :) = [a b keep(u)];
    end
    % 0.5.1: units must be separate stretches of recording; overlapping or
    % repeated intervals would count the same samples as more than one
    % independent unit (pseudoreplication) and shrink p for no reason
    spans = sortrows(spans);
    for u = 2:size(spans, 1)
        if spans(u, 1) <= spans(u - 1, 2)
            error(['nullpow: intervals %d and %d share samples (%d to %d); each unit must be a ' ...
                'separate stretch of the recording'], min(spans(u-1:u, 3)), max(spans(u-1:u, 3)), ...
                spans(u, 1), min(spans(u-1:u, 2)));
        end
    end
end
nunit = numel(cond);
n_a = sum(cond == 1); n_b = sum(cond == 2);
if n_a < 2 || n_b < 2
    error('nullpow: each condition needs at least two units (A has %d, B has %d)', n_a, n_b);
end

% ---- each unit's log power spectrum
nwin = round(opt.winsec * srate);
minlen = min(cellfun(@(s) size(s, 2), segs));
if minlen < 8
    error('nullpow: a unit is shorter than 8 samples');
end
nwin = min(nwin, minlen);
noverlap = floor(opt.overlap * nwin);
nfreq_all = floor(nwin / 2) + 1;
freqs_all = (0:nfreq_all-1)' * srate / nwin;
fr = opt.freqrange;
fsel = find(freqs_all >= fr(1) & freqs_all <= min(fr(2), srate / 2));
if isempty(fsel)
    error('nullpow: no frequency bin falls inside freqrange');
end
bsel = find(freqs_all >= opt.band(1) & freqs_all <= opt.band(2));
if isempty(bsel)
    error('nullpow: no frequency bin falls inside the band');
end
nc = numel(chans); nf = numel(fsel);
P = zeros(nunit, nc, nf);         % 10*log10 power per unit, channel, frequency
B = zeros(nunit, nc);             % 10*log10 band power per unit, channel
for u = 1:nunit
    pw = welch_psd(segs{u}, srate, nwin, noverlap);   % nc x nfreq_all, linear
    tested = pw(:, unique([fsel(:); bsel(:)]));
    if any(~isfinite(tested(:)))
        error(['nullpow: unit %d has a power value that is not finite: the data are too large in ' ...
            'magnitude and the power overflowed. Rescale the data (for example to microvolts or volts)'], u);
    end
    if any(~(tested(:) > 0))
        [badc, ~] = find(~(tested > 0), 1);
        error(['nullpow: unit %d, channel %d has no power at a tested frequency (a flat or ' ...
            'disconnected channel); its log power is undefined. Leave that unit or channel out'], ...
            u, chans(badc));
    end
    P(u, :, :) = reshape(10 * log10(max(pw(:, fsel), realmin)), [1 nc nf]);
    B(u, :) = 10 * log10(max(mean(pw(:, bsel), 2), realmin))';
end

% ---- the shuffles
exact = false;
if ~isempty(opt.perms)
    perms = opt.perms;
    if size(perms, 2) ~= nunit
        error('nullpow: perms must have one column per unit (%d)', nunit);
    end
    if ~isnumeric(perms) || ~isreal(perms) || isempty(perms) || any(~isfinite(perms(:))) || ...
            any(perms(:) ~= 1 & perms(:) ~= 2)
        error('nullpow: perms must hold only 1 (A) and 2 (B) labels; found other values');
    end
    if any(sum(perms == 1, 2) ~= n_a) || any(sum(perms == 2, 2) ~= n_b)
        error('nullpow: every row of perms must be a relabeling that keeps %d units in A and %d in B', n_a, n_b);
    end
    ncomb = round(nchoosek_safe(nunit, n_a));
    nrow = size(perms, 1);
    ndist = size(unique(perms, 'rows'), 1);
    if ndist == ncomb && nrow == ncomb
        exact = true;      % every relabeling once: the exact test
    else
        % rows are taken as uniform random draws; far more repeats than such
        % draws give means they are not (0.5.1)
        lam = nrow - ncomb * (1 - (1 - 1 / ncomb) ^ nrow);
        if (nrow - ndist) > lam + 6 * sqrt(max(lam, 0)) + 3
            error(['nullpow: perms repeats rows far more often than uniform random relabelings would ' ...
                '(%d repeats among %d rows of %d possible relabelings; about %.0f expected). Give ' ...
                'random draws, or every relabeling once'], nrow - ndist, nrow, ncomb, lam);
        end
    end
else
    ncomb = nchoosek_safe(nunit, n_a);
    if ncomb < 1e15
        ncomb = round(ncomb);     % gammaln leaves rounding error on a whole number
    end
    if ncomb <= opt.nperm
        exact = true;
        idx = nchoosek(1:nunit, n_a);
        perms = 2 * ones(size(idx, 1), nunit);
        for r = 1:size(idx, 1)
            perms(r, idx(r, :)) = 1;
        end
    else
        if ~isempty(opt.seed)
            try
                rng(opt.seed, 'twister');
            catch
                rand('twister', opt.seed); %#ok<RAND>
            end
        end
        perms = zeros(opt.nperm, nunit);
        for r = 1:opt.nperm
            [~, order] = sort(rand(1, nunit));
            perms(r, :) = cond(order);
        end
    end
end
nperm = size(perms, 1);

% ---- can a hit pass the correction at all with this many shuffles?
ntests = nc * nf;
if exact
    pmin = 1 / nperm;
    if n_a == n_b
        pmin = 2 / nperm;     % the swapped labeling is as far from zero as the observed one
    end
else
    pex = 1 / round(nchoosek_safe(nunit, n_a));
    if n_a == n_b
        pex = 2 * pex;
    end
    pmin = max(1 / (nperm + 1), pex);
end
if ~strcmp(correction, 'none') && pmin * ntests > opt.alpha
    if exact
        fix = 'Every relabeling is already used, so more shuffles cannot help: add units or narrow freqrange or chans.';
    else
        fix = sprintf('For a lone effect, raise nperm to at least %d or narrow freqrange or chans.', ceil(ntests / opt.alpha));
    end
    warning('nullpow:nperm', ['nullpow: %d tests and a smallest possible p of %.2g: ' ...
        'under %s fewer than %d hits at that p cannot pass alpha %.2g. %s'], ...
        ntests, pmin, correction, ceil(pmin * ntests / opt.alpha), opt.alpha, fix);
end

% ---- observed and shuffled statistics
Pm = reshape(P, nunit, nc * nf);
d_obs = mean_diff(Pm, cond);
b_obs = mean_diff(B, cond);
ge = zeros(1, nc * nf); geb = zeros(1, nc);
for r = 1:nperm
    lr = perms(r, :);
    ge = ge + (abs(mean_diff(Pm, lr)) >= abs(d_obs) - 1e-12);
    geb = geb + (abs(mean_diff(B, lr)) >= abs(b_obs) - 1e-12);
end
if exact
    p = ge / nperm;            % the observed labeling is one of the enumerated ones
    pb = geb / nperm;
else
    p = (1 + ge) / (nperm + 1);
    pb = (1 + geb) / (nperm + 1);
    % 0.5.1: no p below what the exact test can give (1/C, or 2/C with equal
    % groups); the larger of a valid p and a constant stays valid
    p = max(p, pex);
    pb = max(pb, pex);
end
p_corr = adjust_p(p, correction);
pb_corr = adjust_p(pb, correction);

% ---- the result
if isempty(opt.labels)
    lbl = arrayfun(@(c) sprintf('ch%d', c), 1:nchan, 'UniformOutput', false);
else
    lbl = opt.labels;
end
res = struct();
res.freqs = freqs_all(fsel)';
res.chans = chans;
res.chan_labels = lbl(chans);
res.unit = unit;
res.n_a = n_a; res.n_b = n_b;
res.mean_a_db = reshape(mean(Pm(cond == 1, :), 1), nc, nf);
res.mean_b_db = reshape(mean(Pm(cond == 2, :), 1), nc, nf);
res.diff_db = reshape(d_obs, nc, nf);
res.p = reshape(p, nc, nf);
res.p_corr = reshape(p_corr, nc, nf);
res.sig = res.p_corr < opt.alpha;
res.band = opt.band;
res.band_a_db = mean(B(cond == 1, :), 1);
res.band_b_db = mean(B(cond == 2, :), 1);
res.band_diff_db = b_obs;
res.p_band = pb;
res.p_band_corr = pb_corr;
res.sig_band = pb_corr < opt.alpha;
res.nperm = nperm;
res.exact = exact;
res.min_p = pmin;
res.version = '0.5.2';
res.correction = correction;
res.alpha = opt.alpha;
res.seed = opt.seed;
res.settings = struct('winsec', nwin / srate, 'overlap', opt.overlap, 'freqrange', opt.freqrange, ...
                      'srate', srate, 'nwin', nwin);
end

% =========================================================================
function d = mean_diff(X, lab)
% Mean of the rows labeled 1 minus the mean of the rows labeled 2.
d = mean(X(lab == 1, :), 1) - mean(X(lab == 2, :), 1);
end

% =========================================================================
function pw = welch_psd(x, srate, nwin, noverlap)
% Welch power of each row of x (channels x samples): Hann window, mean
% removed per segment, plain |fft|^2 averaged over segments, divided by
% srate*sum(w^2). This is the two-sided density at the positive bins: a
% one-sided Welch estimate (pwelch) is twice this at every bin except 0 Hz
% and Nyquist, 3.01 dB higher. The offset is the same in A and B and cancels
% in every A minus B difference; mean_a_db and mean_b_db carry it.
step = nwin - noverlap;
nsamp = size(x, 2);
starts = 0:step:(nsamp - nwin);
w = hann_window(nwin);
nfreq = floor(nwin / 2) + 1;
pw = zeros(size(x, 1), nfreq);
for s = starts
    raw = x(:, s + (1:nwin));
    seg = bsxfun(@minus, raw, mean(raw, 2));
    % 0.5.1: a constant row is exactly flat, not rounding residue
    seg(max(abs(seg), [], 2) <= 16 * eps * max(abs(raw), [], 2), :) = 0;
    f = fft(bsxfun(@times, seg, w'), [], 2);
    pw = pw + abs(f(:, 1:nfreq)).^2;
end
pw = pw / (numel(starts) * srate * sum(w.^2));
end

% =========================================================================
function w = hann_window(nwin)
if nwin == 1
    w = 1;
    return
end
n = (0:nwin-1)';
w = 0.5 - 0.5 * cos(2 * pi * n / (nwin - 1));
end

% =========================================================================
function c = nchoosek_safe(n, k)
% Number of relabelings, without overflow warnings for large n.
c = exp(gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1));
end

% =========================================================================
function q = adjust_p(p, correction)
% Same adjustment as nullcoh: Benjamini-Hochberg step-up, Bonferroni, none.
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
