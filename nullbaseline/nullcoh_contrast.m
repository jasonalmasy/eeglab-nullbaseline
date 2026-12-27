function out = nullcoh_contrast(A, B, varargin)
% NULLCOH_CONTRAST  Coherence in condition A against condition B, across
% subjects, tested with EEGLAB's statcond and corrected across features.
%
% Usage:
%   out = nullcoh_contrast(A, B, 'pairs', pairs);
%   out = nullcoh_contrast(A, B, 'key', value, ...);
%
% The surrogate floor of nullcoh answers "is there coherence here at all".
% It does not answer "does coherence differ between two conditions". This
% function does: it collects one coherence value per subject, condition,
% channel pair and band, hands the two conditions to EEGLAB's statcond
% (paired or unpaired, permutation, bootstrap or parametric), and corrects
% the p values across every pair and band tested (false discovery rate by
% default). The statistics are statcond's; nothing is re-implemented here.
% Needs EEGLAB on the path.
%
% Inputs:
%   A, B   - the two conditions, one entry per subject (or per recording):
%            EEGLAB datasets (for example ALLEEG([1 3 5]) and
%            ALLEEG([2 4 6])), or cell arrays of data arrays, each channels
%            x samples (continuous) or channels x samples x trials
%            (epoched); with data arrays give 'srate'. Each entry must be a
%            different person: average or drop repeated sessions first.
%
% Who is who (0.5.1). A paired test is only right when A{k} and B{k} are the
% same person, and an unpaired test only when the two groups share nobody.
% Counting entries cannot tell these apart, so the design is no longer
% guessed from the group sizes. Subject IDs are read from EEG.subject, or
% given with 'subjects_a' and 'subjects_b'. With IDs, a paired design must
% hold the same people in A and B (B is put in A's order, whatever order it
% came in), an unpaired design must hold different people, and a person
% listed twice in one condition is refused. Without IDs say 'paired', 'on'
% or 'off' yourself; 'on' then pairs by position and says so.
%
% Optional inputs ('key', value):
%   'pairs'      - P x 2 channel indices, or a P x 2 cell array of labels,
%                  e.g. {'Fz' 'F2'; 'Fpz' 'AFz'}; labels are looked up in
%                  each dataset {[1 2]}
%   'bands'      - Nb x 2 matrix of [fmin fmax] in Hz, inclusive, one band
%                  per row {[8 12]}
%   'measure'    - 'coh'  magnitude-squared coherence
%                  'icoh' absolute imaginary part of coherency, which
%                         same-instant mixing of independent sources
%                         (volume conduction) does not raise on average
%                  {'coh'}
%   'value'      - 'observed'  the band value as measured
%                  'corrected' the band value minus that recording's own
%                              surrogate floor (see 'nsurr', 'method')
%                  {'observed'}
%   'paired'     - 'on', 'off' or 'auto'. 'auto' needs subject IDs: paired
%                  when A and B hold the same people, unpaired when they
%                  share nobody, refused otherwise {'auto'}
%   'subjects_a', 'subjects_b' - cell arrays of subject IDs (text or
%                  numbers), one per entry; override EEG.subject {{}}
%   'statmethod' - statcond's 'method': 'perm', 'bootstrap' or 'param'
%                  {'perm'}. 'bootstrap' is offered for unpaired designs
%                  only: EEGLAB's paired bootstrap draws each value from the
%                  other condition two times in three, which is not centered
%                  on "no difference", so it is refused here.
%   'naccu'      - statcond's number of permutations or bootstraps {5000}
%   'correction' - 'fdr' (Benjamini-Hochberg), 'bonferroni' or 'none',
%                  across every pair and band {'fdr'}
%   'alpha'      - level for the significance flags {0.05}
%   'winsec', 'overlap' - Welch window (s) and overlap fraction, as in
%                  nullcoh {2, 0.5}
%   'nsurr', 'method' - surrogates per recording and surrogate method, used
%                  only with 'value', 'corrected' {200, 'phase'}
%   'seed'       - integer seed for the surrogates and for statcond's
%                  shuffles; [] for unseeded {1}
%   'srate'      - sampling rate in Hz (data arrays only)
%   'labels'     - channel labels (data arrays only)
%   'outfile'    - CSV file to write, one row per pair and band {''}
%   'verbose'    - 'on' or 'off' {'on'}
%
% Output:
%   out.values_a, out.values_b - P x Nb x subjects, the collected values
%   out.mean_a, out.mean_b, out.diff - P x Nb, means and A minus B
%   out.t, out.df     - statcond's statistic and degrees of freedom
%   out.p_statcond    - statcond's p values, two-tailed, as returned
%   out.p             - the p values used. For 'perm' and 'bootstrap' they
%                       are computed from statcond's own resampled
%                       statistics by one fixed rule, so they do not depend
%                       on the EEGLAB version: each tail is (1 + count)/
%                       (naccu + 1), a resample that ties the observed
%                       statistic counts, and p is twice the smaller tail,
%                       at most 1 (Phipson and Smyth, 2010). This is the
%                       rule EEGLAB itself adopted in late December 2026;
%                       older EEGLAB returned p = 0 for such cases. p is
%                       also never below out.min_p, the smallest value the
%                       design can give: 2/(naccu+1), and for 'perm' 2/2^n
%                       for n paired subjects or 2/C(nA+nB, nA) for two
%                       groups. With few subjects that minimum is large
%                       (0.25 for three pairs): at least six pairs are
%                       needed for p below 0.05. For 'param', out.p is
%                       statcond's p.
%   out.undefined     - true where the test does not exist: the values do
%                       not vary between the conditions (every paired
%                       difference is the same, or both groups are
%                       constant), so t is 0/0. There p, p_corr and t are
%                       NaN, nothing is flagged, and the test is left out
%                       of the correction (out.ntests counts the rest).
%   out.p_corr        - out.p corrected across the out.ntests defined tests
%   out.sig           - out.p_corr < alpha
%   out.subjects_a, out.subjects_b, out.order_b - the IDs as tested and the
%                       order B was put in to match A (paired, with IDs)
%   out.nsegments_a, out.nsegments_b - Welch segments per recording. Raw
%                       coherence is biased upward by about 1/K, so the
%                       function warns when recordings differ in length.
%   out.eeglab_version, out.statcond_file, out.p_rule - what ran
%   out.table         - the rows written to the CSV, with a header
%   and the settings used.
%
% For a full group analysis (more than two conditions, several factors,
% covariates, cluster correction over channels) use EEGLAB's STUDY
% statistics or the LIMO EEG toolbox; this function covers the two-condition
% contrast on coherence features.
%
% Example (12 subjects recorded in both conditions, two frontal pairs):
%   out = nullcoh_contrast(ALLEEG(1:12), ALLEEG(13:24), 'paired', 'on', ...
%         'pairs', {'Fz' 'F2'; 'Fpz' 'AFz'}, 'bands', [8 12; 12 30]);
% Two separate groups of people:
%   out = nullcoh_contrast(groupA, groupB, 'paired', 'off', 'srate', 256);
%
% See also: nullcoh, statcond, pop_nullcoh, nullcoh_batch
%
% Copyright (c) 2026 Jason Almasy. BSD-3-Clause license (see LICENSE).

if nargin < 2
    help nullcoh_contrast;
    error('nullcoh_contrast: give the two conditions, A and B');
end
if ~exist('statcond', 'file')
    error('nullcoh_contrast: EEGLAB is not on the path (statcond is needed)');
end

g = struct('pairs', [1 2], 'bands', [8 12], 'measure', 'coh', ...
           'value', 'observed', 'paired', 'auto', 'statmethod', 'perm', ...
           'naccu', 5000, 'correction', 'fdr', 'alpha', 0.05, ...
           'winsec', 2, 'overlap', 0.5, 'nsurr', 200, 'method', 'phase', ...
           'seed', 1, 'srate', [], 'labels', {{}}, 'outfile', '', ...
           'verbose', 'on', 'subjects_a', {{}}, 'subjects_b', {{}});
if mod(numel(varargin), 2) ~= 0
    error('nullcoh_contrast: optional inputs must be key, value pairs');
end
for k = 1:2:numel(varargin)
    key = lower(varargin{k});
    if strcmp(key, 'band')
        key = 'bands';
    end
    if ~isfield(g, key)
        error('nullcoh_contrast: unknown option ''%s''', varargin{k});
    end
    g.(key) = varargin{k+1};
end
measure = lower(g.measure);
if ~any(strcmp(measure, {'coh', 'icoh'}))
    error('nullcoh_contrast: measure must be ''coh'' or ''icoh''');
end
valkind = lower(g.value);
if ~any(strcmp(valkind, {'observed', 'corrected'}))
    error('nullcoh_contrast: value must be ''observed'' or ''corrected''');
end
statmethod = lower(g.statmethod);
if ~any(strcmp(statmethod, {'perm', 'bootstrap', 'param'}))
    error('nullcoh_contrast: statmethod must be ''perm'', ''bootstrap'' or ''param''');
end
correction = lower(g.correction);
if ~any(strcmp(correction, {'fdr', 'bonferroni', 'none'}))
    error('nullcoh_contrast: correction must be ''fdr'', ''bonferroni'' or ''none''');
end
bands = g.bands;
if ~isnumeric(bands) || isempty(bands) || size(bands, 2) ~= 2 || any(~isfinite(bands(:))) || ...
        any(bands(:, 2) < bands(:, 1)) || any(bands(:) < 0)
    error('nullcoh_contrast: bands must be an Nb x 2 matrix of [fmin fmax]');
end
if ~isnumeric(g.naccu) || ~isscalar(g.naccu) || ~isfinite(g.naccu) || g.naccu < 1 || g.naccu ~= round(g.naccu)
    error('nullcoh_contrast: naccu must be a whole number, 1 or more');
end
if ~isnumeric(g.alpha) || ~isscalar(g.alpha) || ~(g.alpha > 0 && g.alpha < 1)
    error('nullcoh_contrast: alpha must lie between 0 and 1');
end
verbose = strcmpi(g.verbose, 'on');

[datA, srA, labA, idA] = unpack(A, g, 'A');
[datB, srB, labB, idB] = unpack(B, g, 'B');
nA = numel(datA);
nB = numel(datB);
idA = settle_ids(idA, g.subjects_a, nA, 'A', 'subjects_a');
idB = settle_ids(idB, g.subjects_b, nB, 'B', 'subjects_b');
if nA < 2 || nB < 2
    error('nullcoh_contrast: each condition needs at least two entries');
end
if any([srA srB] ~= srA(1))
    error('nullcoh_contrast: every recording must have the same sampling rate');
end
srate = srA(1);

% ---- the design: who is in A, who is in B (0.5.1)
paired = lower(g.paired);
if ~ischar(paired) || ~any(strcmp(paired, {'on', 'off', 'auto'}))
    error('nullcoh_contrast: paired must be ''on'', ''off'' or ''auto''');
end
if isempty(idA) ~= isempty(idB)
    error('nullcoh_contrast: subject IDs were found for one condition only; give them for both or for neither');
end
haveids = ~isempty(idA);
order_b = 1:nB;
if haveids
    no_duplicates(idA, 'A');
    no_duplicates(idB, 'B');
    shared = intersect(idA, idB);
end
if strcmp(paired, 'auto')
    if ~haveids
        error(['nullcoh_contrast: say ''paired'', ''on'' (the same people in A and B, in the same order) ' ...
            'or ''paired'', ''off'' (different people). Without subject IDs the design cannot be told ' ...
            'from the number of entries, and the wrong choice changes the result']);
    end
    if numel(shared) == nA && nA == nB
        paired = 'on';
    elseif isempty(shared)
        paired = 'off';
    else
        error(['nullcoh_contrast: %d of the subjects are in both conditions and the rest in one only ' ...
            '(for example %s). A paired test needs the same people in both, an unpaired test needs ' ...
            'different people: drop the unmatched entries or split the analysis'], numel(shared), shared{1});
    end
end
if strcmp(paired, 'on')
    if nA ~= nB
        error('nullcoh_contrast: a paired design needs the same number of entries in A and B');
    end
    if haveids
        missing = setdiff(idA, idB);
        if ~isempty(missing)
            error(['nullcoh_contrast: paired design, but subject %s is in A and not in B. ' ...
                'Every person must be in both conditions'], missing{1});
        end
        for k = 1:nA
            order_b(k) = find(strcmp(idA{k}, idB), 1);
        end
        datB = datB(order_b); labB = labB(order_b); idB = idB(order_b);
        if verbose && ~isequal(order_b, 1:nB)
            fprintf('nullcoh_contrast: condition B was put in the subject order of A\n');
        end
    else
        warning('nullcoh_contrast:positional', ['nullcoh_contrast: no subject IDs, so the pairing is by position: ' ...
            'entry k of A and entry k of B are taken to be the same person. Set EEG.subject or give ' ...
            '''subjects_a'' and ''subjects_b'' to have this checked']);
    end
else
    if haveids && ~isempty(shared)
        error(['nullcoh_contrast: unpaired design, but subject %s is in both groups. An unpaired test ' ...
            'needs different people in A and B; use ''paired'', ''on'' for the same people'], shared{1});
    end
end
if strcmp(statmethod, 'bootstrap') && strcmp(paired, 'on')
    error(['nullcoh_contrast: the paired bootstrap is not offered. EEGLAB''s paired bootstrap ' ...
        '(surrogdistrib) draws each value from the other condition two times in three, so its null is ' ...
        'not centered on "no difference". Use ''statmethod'', ''perm'' for a paired design']);
end

% ---- one value per recording, pair and band
if strcmp(valkind, 'corrected')
    nsurr = g.nsurr;
    if ~isnumeric(nsurr) || ~isscalar(nsurr) || ~(nsurr >= 1)
        error('nullcoh_contrast: nsurr must be at least 1 with ''value'', ''corrected''');
    end
else
    nsurr = 0;                 % the observed value needs no surrogates and no random numbers
end
[VA, plA, KA] = collect(datA, labA, srate, g, bands, measure, valkind, nsurr, 'A', verbose);
[VB, plB, KB] = collect(datB, labB, srate, g, bands, measure, valkind, nsurr, 'B', verbose);
pairlabels = plA{1};
% the same electrodes in every recording
allpl = [plA plB];
for k = 2:numel(allpl)
    if ~isequal(lower(allpl{k}), lower(pairlabels))
        error(['nullcoh_contrast: the channel pairs do not name the same electrodes in every recording ' ...
            '(first recording: %s; another: %s). Channel indices point at different electrodes when ' ...
            'montages differ: give ''pairs'' as labels'], pairlabels{1}, allpl{k}{1});
    end
end
if any([KA KB] ~= KA(1))
    warning('nullcoh_contrast:segments', ['nullcoh_contrast: the recordings differ in length (%d to %d ' ...
        'Welch segments). Raw coherence is biased upward by about 1 over the number of segments, so ' ...
        'unequal lengths can create or hide a difference: trim the recordings to a common length'], ...
        min([KA KB]), max([KA KB]));
end
npair = size(VA, 1);
nband = size(bands, 1);
nfeat = npair * nband;

% ---- statcond
if ~isempty(g.seed)
    try
        rng(g.seed, 'twister');
    catch
        rand('twister', g.seed); %#ok<RAND>
    end
end
FA = reshape(VA, nfeat, nA);
FB = reshape(VB, nfeat, nB);
% A test exists only where the values vary between the conditions. With
% every paired difference the same (identical conditions are the plain
% case), or both groups constant, t is 0/0. Such features are marked
% undefined here, before statcond, at the precision statcond works in
% (single), and are never turned into a p value afterwards.
scale = max(abs([FA FB]), [], 2);
tiny = 100 * eps('single') * max(scale, realmin);
if strcmp(paired, 'on')
    undefined = std(FA - FB, 0, 2) <= tiny;
else
    undefined = std(FA, 0, 2) <= tiny & std(FB, 0, 2) <= tiny;
end
[t, df, ps, surr] = statcond({FA FB}, 'paired', paired, 'method', statmethod, ...
    'naccu', g.naccu, 'verbose', 'off');
t = reshape(double(t), nfeat, 1);
ps = reshape(double(ps), nfeat, 1);
undefined = undefined | ~isfinite(t);
min_p = 0;
if strcmp(statmethod, 'param')
    if ~isempty(surr)
        error(['nullcoh_contrast: this EEGLAB did not run the parametric test. statcond replaced it by a ' ...
            'permutation test because fcdf (Statistics Toolbox) is missing, as EEGLAB 2026.1.0 does. ' ...
            'Ask for ''statmethod'', ''perm'', or update EEGLAB']);
    end
    p = ps;
    p_rule = 'statcond parametric p, as returned';
else
    % One rule on every EEGLAB version, from statcond's own resampled
    % statistics: each tail (1 + count)/(naccu + 1), ties counted, twice the
    % smaller tail, at most 1. A resample without a defined statistic counts
    % against the observed value in both tails.
    S = double(reshape(surr, nfeat, []));
    nacc = size(S, 2);
    tolv = 100 * eps('single') * abs(t);
    tolv(~isfinite(tolv)) = 0;
    nanS = sum(isnan(S), 2);
    p_right = (1 + nanS + sum(bsxfun(@ge, S, t - tolv), 2)) / (nacc + 1);
    p_left  = (1 + nanS + sum(bsxfun(@le, S, t + tolv), 2)) / (nacc + 1);
    p = min(1, 2 * min(p_right, p_left));
    min_p = 2 / (nacc + 1);
    if strcmp(statmethod, 'perm')
        if strcmp(paired, 'on')
            min_p = max(min_p, 2 / 2^nA);
        else
            min_p = max(min_p, 2 / nchoosek(nA + nB, nA));
        end
    end
    p = max(p, min_p);
    p_rule = 'plus-one rank of the observed statistic among statcond''s resampled statistics, two-tailed';
end
p(undefined) = NaN;
t(undefined) = NaN;
ok = ~undefined & isfinite(p);
pc = NaN(nfeat, 1);
if any(ok)
    pc(ok) = adjust_p(p(ok)', correction)';
end

out = struct();
out.pairlabels = pairlabels;
out.bands = bands;
out.measure = measure;
out.value = valkind;
out.paired = paired;
out.statmethod = statmethod;
out.naccu = g.naccu;
out.correction = correction;
out.alpha = g.alpha;
out.seed = g.seed;
out.srate = srate;
out.winsec = g.winsec;
out.overlap = g.overlap;
out.n_a = nA;
out.n_b = nB;
out.values_a = VA;
out.values_b = VB;
out.mean_a = mean(VA, 3);
out.mean_b = mean(VB, 3);
out.diff = out.mean_a - out.mean_b;
out.t = reshape(t, npair, nband);
out.df = df;
out.min_p = min_p;
out.p_statcond = reshape(ps, npair, nband);
out.p = reshape(p, npair, nband);
out.p_corr = reshape(pc, npair, nband);
out.sig = out.p_corr < g.alpha;          % NaN (undefined) is never flagged
out.undefined = reshape(undefined, npair, nband);
out.ntests = sum(ok);
out.p_rule = p_rule;
out.subjects_a = idA;
out.subjects_b = idB;
out.order_b = order_b;
out.nsegments_a = KA;
out.nsegments_b = KB;
if strcmp(valkind, 'corrected')
    out.surr_method = lower(g.method);
    out.nsurr = nsurr;
else
    out.surr_method = '';
    out.nsurr = 0;
end
out.statcond_file = which('statcond');
out.eeglab_version = '';
if exist('eeg_getversion', 'file')
    try
        out.eeglab_version = eeg_getversion;
    catch
        out.eeglab_version = '';
    end
end
out.version = '0.5.1';

header = {'pair', 'band_lo', 'band_hi', 'measure', 'mean_a', 'mean_b', ...
    'diff', 't', 'p', ['p_' correction]};
rows = cell(nfeat, numel(header));
r = 0;
for b = 1:nband
    for k = 1:npair
        r = r + 1;
        rows(r, :) = {pairlabels{k}, bands(b, 1), bands(b, 2), measure, ...
            out.mean_a(k, b), out.mean_b(k, b), out.diff(k, b), out.t(k, b), ...
            out.p(k, b), out.p_corr(k, b)};
    end
end
out.table = [header; rows];
if ~isempty(g.outfile)
    write_csv(g.outfile, out.table);
end

if verbose
    fprintf('\nCoherence contrast, A (%d) against B (%d), %s, statcond ''%s'' with %d resamples\n', ...
        nA, nB, onoff_txt(paired), statmethod, g.naccu);
    fprintf('%d pair(s) x %d band(s) = %d tests; measure %s, %s values; correction %s\n', ...
        npair, nband, nfeat, measure, valkind, correction);
    if nfeat <= 24
        fprintf('%-16s %11s %9s %9s %9s %8s %9s %12s\n', 'pair', 'band (Hz)', ...
            'mean A', 'mean B', 'A - B', 't', 'p', ['p (' correction ')']);
        for r = 1:nfeat
            fprintf('%-16s %5g-%-5g %9.4f %9.4f %9.4f %8.2f %9.4f %12.4f\n', rows{r, 1}, ...
                rows{r, 2}, rows{r, 3}, rows{r, 5}, rows{r, 6}, rows{r, 7}, rows{r, 8}, ...
                rows{r, 9}, rows{r, 10});
        end
    end
    fprintf('Smallest p %.4g, smallest corrected p %.4g; %d of %d tests pass %s-corrected p < %g\n', ...
        min(p), min(pc), sum(pc < g.alpha), sum(ok), correction, g.alpha);
    if any(undefined)
        fprintf(['%d test(s) undefined: the values do not vary between the conditions, so there is ' ...
            'nothing to test (p shown as NaN, not flagged, left out of the correction)\n'], sum(undefined));
    end
    if min_p > g.alpha
        fprintf('The smallest p this design can give is %.3g, so nothing can pass: add subjects\n', min_p);
    end
    if ~isempty(g.outfile)
        fprintf('Table written to %s\n', g.outfile);
    end
end
end

% =========================================================================
function s = onoff_txt(paired)
if strcmp(paired, 'on')
    s = 'paired';
else
    s = 'unpaired';
end
end

% =========================================================================
function [dat, sr, lab, ids] = unpack(X, g, name)
% Data arrays, sampling rates, channel labels and subject IDs (EEG.subject,
% {} unless every entry has one) of one condition.
ids = {};
if isstruct(X)
    n = numel(X);
    dat = cell(1, n); sr = zeros(1, n); lab = cell(1, n);
    if isfield(X, 'subject')
        ids = cell(1, n);
        for k = 1:n
            ids{k} = id_text(X(k).subject);
        end
        if all(cellfun(@isempty, ids))
            ids = {};      % none given: positional design (0.5.1: partial sets are not dropped)
        end
    end
    for k = 1:n
        if ~isfield(X, 'data') || isempty(X(k).data)
            error('nullcoh_contrast: dataset %d of condition %s is empty', k, name);
        end
        dat{k} = X(k).data;
        sr(k) = X(k).srate;
        if isfield(X, 'chanlocs') && ~isempty(X(k).chanlocs) && isfield(X(k).chanlocs, 'labels')
            lab{k} = {X(k).chanlocs.labels};
        else
            lab{k} = {};
        end
    end
elseif iscell(X)
    n = numel(X);
    if isempty(g.srate)
        error('nullcoh_contrast: give ''srate'' when the conditions are data arrays');
    end
    dat = X(:)';
    sr = g.srate * ones(1, n);
    lab = repmat({g.labels}, 1, n);
else
    error('nullcoh_contrast: condition %s must be EEGLAB datasets or a cell array of data arrays', name);
end
end

% =========================================================================
function [V, pairlabels, K] = collect(dat, lab, srate, g, bands, measure, valkind, nsurr, name, verbose)
% V(pair, band, recording): the band value of each recording. pairlabels{k}
% are the pair labels of recording k, K(k) its number of Welch segments.
n = numel(dat);
nband = size(bands, 1);
V = [];
pairlabels = cell(1, n);
K = zeros(1, n);
for k = 1:n
    labels = lab{k};
    nchan = size(dat{k}, 1);
    if isempty(labels)
        labels = cell(1, nchan);
        for c = 1:nchan
            labels{c} = sprintf('ch%d', c);
        end
    end
    pairs = resolve_pairs(g.pairs, labels, sprintf('entry %d of condition %s', k, name));
    wide = [min(bands(:, 1)) max(bands(:, 2))];
    opts = {'band', wide, 'winsec', g.winsec, 'overlap', g.overlap, ...
        'nsurr', nsurr, 'labels', labels, 'correction', 'none'};
    if nsurr == 0
        opts = [opts {'method', 'phase', 'seed', []}]; %#ok<AGROW>   observed only
    elseif isempty(g.seed)
        opts = [opts {'method', g.method, 'seed', []}]; %#ok<AGROW>
    else
        opts = [opts {'method', g.method, 'seed', g.seed + k - 1}]; %#ok<AGROW>
    end
    res = nullcoh(dat{k}, srate, pairs, opts{:});
    if k == 1
        V = zeros(size(pairs, 1), nband, n);
    end
    pairlabels{k} = res.pairlabels;
    K(k) = res.nsegments;
    for b = 1:nband
        inb = res.freqs(:)' >= bands(b, 1) & res.freqs(:)' <= bands(b, 2);
        if ~any(inb)
            error('nullcoh_contrast: no frequency bins inside band %g-%g Hz; widen it or lengthen the window', ...
                bands(b, 1), bands(b, 2));
        end
        if strcmp(measure, 'coh')
            v = mean(res.obs_spec(:, inb), 2);
            f = mean(res.floor_spec(:, inb), 2);
        else
            v = mean(abs(res.icoh_spec(:, inb)), 2);
            f = mean(res.icoh_floor_spec(:, inb), 2);
        end
        if strcmp(valkind, 'corrected')
            v = v - f;
        end
        V(:, b, k) = v;
    end
    if verbose
        fprintf('nullcoh_contrast: condition %s, entry %d of %d done\n', name, k, n);
    end
end
end

% =========================================================================
function idx = resolve_pairs(pairs, labels, where)
if ~iscell(pairs)
    idx = pairs;
    if size(idx, 2) ~= 2
        error('nullcoh_contrast: pairs must be a P x 2 matrix');
    end
    if any(idx(:) < 1) || any(idx(:) > numel(labels))
        error('nullcoh_contrast: channel index out of range in %s', where);
    end
    return
end
if size(pairs, 2) ~= 2
    error('nullcoh_contrast: pairs must be a P x 2 cell array of labels');
end
idx = zeros(size(pairs));
for k = 1:numel(pairs)
    hit = find(strcmpi(pairs{k}, labels));
    if isempty(hit)
        error('nullcoh_contrast: channel ''%s'' not found in %s', pairs{k}, where);
    end
    if numel(hit) > 1
        error('nullcoh_contrast: channel label ''%s'' appears %d times in %s; labels must be unique', ...
            pairs{k}, numel(hit), where);
    end
    idx(k) = hit;
end
end

% =========================================================================
function s = id_text(v)
% A subject ID as text ('' when there is none).
if ischar(v)
    s = strtrim(v);
elseif isnumeric(v) && isscalar(v) && isfinite(v)
    s = num2str(v);
else
    s = '';
end
end

% =========================================================================
function ids = as_ids(v, n, name)
if ~iscell(v)
    if isnumeric(v)
        v = num2cell(v);
    else
        error('nullcoh_contrast: %s must be a cell array of subject IDs, one per entry', name);
    end
end
if numel(v) ~= n
    error('nullcoh_contrast: %s needs one ID per entry (%d given, %d entries)', name, numel(v), n);
end
ids = cell(1, n);
for k = 1:n
    ids{k} = id_text(v{k});
    if isempty(ids{k})
        error('nullcoh_contrast: %s holds an empty or unreadable ID at entry %d', name, k);
    end
end
end

% =========================================================================
function ids = settle_ids(found, given, n, name, optname)
% 0.5.1: a condition where some datasets carry EEG.subject and others do not
% is refused (it used to drop every ID and skip the design checks); IDs given
% with subjects_a/subjects_b replace the stored ones, with a warning when the
% two disagree.
if ~isempty(given)
    ids = as_ids(given, n, optname);
    if ~isempty(found) && ~any(cellfun(@isempty, found)) && ~isequal(found, ids)
        k = find(~strcmp(found, ids), 1);
        warning('nullcoh_contrast:override', ['nullcoh_contrast: %s replaces the subject IDs stored ' ...
            'in the datasets of condition %s (entry %d: %s stored, %s given). The given IDs are used; ' ...
            'check that this is intended'], optname, name, k, found{k}, ids{k});
    end
elseif ~isempty(found) && any(cellfun(@isempty, found))
    k = find(cellfun(@isempty, found), 1);
    error(['nullcoh_contrast: dataset %d of condition %s has no subject ID (EEG.subject) while other ' ...
        'datasets in %s have one. Give every dataset an ID, or pass ''%s'' with one ID per entry'], ...
        k, name, name, optname);
else
    ids = found;
end
end

% =========================================================================
function no_duplicates(ids, name)
[u, ~, j] = unique(ids);
if numel(u) < numel(ids)
    cnt = accumarray(j(:), 1);
    d = u{find(cnt > 1, 1)};
    error(['nullcoh_contrast: subject %s appears more than once in condition %s. Each entry must be a ' ...
        'different person: average or drop repeated sessions first'], d, name);
end
end

% =========================================================================
function q = adjust_p(p, correction)
% Same adjustment as nullcoh: Benjamini-Hochberg, Bonferroni or none.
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
function write_csv(fname, table)
fid = fopen(fname, 'w');
if fid < 0
    error('nullcoh_contrast: cannot write %s', fname);
end
for r = 1:size(table, 1)
    for c = 1:size(table, 2)
        v = table{r, c};
        if ischar(v)
            fprintf(fid, '"%s"', strrep(v, '"', '""'));
        elseif isnan(v)
            fprintf(fid, '');
        elseif v == round(v) && abs(v) < 1e9
            fprintf(fid, '%d', v);
        else
            fprintf(fid, '%.6g', v);
        end
        if c < size(table, 2)
            fprintf(fid, ',');
        end
    end
    fprintf(fid, '\n');
end
fclose(fid);
end
