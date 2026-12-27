function [EEG, com] = pop_nullcoh(EEG, varargin)
% POP_NULLCOH  Coherence against a surrogate null (EEGLAB pop-up function).
%
% Usage:
%   >> [EEG, com] = pop_nullcoh(EEG);               % pop-up window
%   >> [EEG, com] = pop_nullcoh(EEG, 'key', value, ...);
%
% Inputs:
%   EEG       - EEGLAB dataset, continuous or epoched; or several datasets
%               (an ALLEEG selection), one per subject, with the same
%               channels and sampling rate
%
% Optional inputs ('key', value):
%   'pairs'   - P x 2 channel indices (1-based) or a P x 2 cell array of
%               channel labels, e.g. {'O1' 'O2'; 'F3' 'F4'} {[1 2]}
%   'band'    - [fmin fmax] in Hz {[8 12]}
%   'winsec'  - Welch window length in seconds {2}
%   'overlap' - window overlap fraction, 0 <= overlap < 1 {0.5}
%   'nsurr'   - number of surrogates {1000}
%   'method'  - 'intersubject' (3 or more datasets), 'phase', 'shift' or
%               'pseudo' (epoched only) {'intersubject' when 3 or more
%               datasets are given, else 'phase'}
%   'seed'    - integer seed for reproducibility; [] for unseeded {1}
%   'correction' - multiple-comparison correction across frequencies and
%               across pairs: 'fdr' (Benjamini-Hochberg), 'bonferroni' or
%               'none' {'fdr'}; raw and corrected p are both reported
%   'plot'    - 'on' or 'off': plot each pair's observed coherence spectrum
%               against the surrogate floor and 95th percentile {'on'}
%
% Outputs:
%   EEG       - the dataset(s), with results in EEG.etc.nullbaseline (the
%               output structure of nullcoh, plus the options used); with
%               several datasets the same results are stored in each
%   com       - history string
%
% The surrogate floor tests whether coherence is above chance. It does not
% remove volume conduction: nearby electrodes that pick up the same source
% clear the floor without any coupling between brain areas. The imaginary
% part of coherency, reported beside the coherence, is the complement (see
% README.md). To compare two conditions across subjects use
% nullcoh_contrast, which calls EEGLAB's statcond.
%
% See also: nullcoh, nullcoh_plot, nullcoh_batch, nullcoh_contrast
%
% Copyright (c) 2026 Jason Almasy. BSD-3-Clause license (see LICENSE).

com = '';
if nargin < 1
    help pop_nullcoh;
    return
end
if isempty(EEG) || ~isfield(EEG, 'data') || isempty(EEG(1).data)
    error('pop_nullcoh: the dataset is empty');
end
nsets = numel(EEG);
if nsets > 1
    if any([EEG.srate] ~= EEG(1).srate)
        error('pop_nullcoh: all datasets must have the same sampling rate');
    end
    if any([EEG.nbchan] ~= EEG(1).nbchan)
        error('pop_nullcoh: all datasets must have the same channels');
    end
end

chanlabels = {};
if isfield(EEG, 'chanlocs') && ~isempty(EEG(1).chanlocs) && isfield(EEG(1).chanlocs, 'labels')
    chanlabels = {EEG(1).chanlocs.labels};
end
% Several datasets are pooled channel by channel, so channel k must be the
% same electrode in each of them (0.5.1).
for k = 2:nsets
    if ~isempty(chanlabels) && ~isempty(EEG(k).chanlocs) && isfield(EEG(k).chanlocs, 'labels') && ...
            ~isequal(lower({EEG(k).chanlocs.labels}), lower(chanlabels))
        error(['pop_nullcoh: dataset %d orders or names its channels differently from dataset 1. ' ...
            'Reorder the channels to match, or use nullcoh_batch with ''mode'', ''pooled'', which ' ...
            'looks each label up in each file'], k);
    end
end
methodlist = {'phase', 'shift', 'pseudo', 'intersubject'};
corrlist = {'fdr', 'bonferroni', 'none'};

if nargin < 2
    % ---- pop-up window
    if nsets >= 3
        defmethod = 4;
    elseif EEG(1).trials > 1
        defmethod = 3;
    else
        defmethod = 1;
    end
    if isempty(chanlabels)
        hint = sprintf('Channels 1 to %d', EEG(1).nbchan);
    else
        hint = sprintf('Channels: %s', strjoin(chanlabels, ' '));
        if numel(hint) > 120
            hint = [hint(1:117) '...'];
        end
    end
    uilist = { ...
        { 'style' 'text' 'string' 'Channel pairs (indices or labels, pairs separated by ;)' } ...
        { 'style' 'edit' 'string' '1 2' } ...
        { 'style' 'text' 'string' hint } ...
        { 'style' 'text' 'string' 'Frequency band in Hz [min max]' } ...
        { 'style' 'edit' 'string' '8 12' } ...
        { 'style' 'text' 'string' 'Window length (s)' } ...
        { 'style' 'edit' 'string' '2' } ...
        { 'style' 'text' 'string' 'Window overlap (fraction, 0 to <1)' } ...
        { 'style' 'edit' 'string' '0.5' } ...
        { 'style' 'text' 'string' 'Number of surrogates' } ...
        { 'style' 'edit' 'string' '1000' } ...
        { 'style' 'text' 'string' 'Surrogate method' } ...
        { 'style' 'popupmenu' 'string' 'Phase randomization (each channel)|Circular time shift|Pseudo-pairs across trials (epoched)|Inter-subject (3+ datasets)' 'value' defmethod } ...
        { 'style' 'text' 'string' 'Random seed (blank = unseeded)' } ...
        { 'style' 'edit' 'string' '1' } ...
        { 'style' 'text' 'string' 'Correction for many frequencies and pairs' } ...
        { 'style' 'popupmenu' 'string' 'False discovery rate (Benjamini-Hochberg)|Bonferroni|None' 'value' 1 } ...
        { 'style' 'checkbox' 'string' 'Plot the spectrum against the floor and 95th percentile' 'value' 1 } };
    geometry = { [2 1] [1] [2 1] [2 1] [2 1] [2 1] [2 1] [2 1] [2 1] [1] };
    result = inputgui('geometry', geometry, 'uilist', uilist, ...
        'title', 'Null-baseline coherence -- pop_nullcoh()', ...
        'helpcom', 'pophelp(''pop_nullcoh'');');
    if isempty(result)
        return
    end
    options = { 'pairs',   parse_pairs(result{1}, chanlabels), ...
                'band',    typed_numbers(result{2}), ...
                'winsec',  str2double(result{3}), ...
                'overlap', str2double(result{4}), ...
                'nsurr',   str2double(result{5}), ...
                'method',  methodlist{result{6}}, ...
                'seed',    typed_numbers(result{7}), ...
                'correction', corrlist{result{8}}, ...
                'plot',    onoff(result{9}) };
else
    options = varargin;
end

% ---- defaults, then user options
if nsets >= 3
    defm = 'intersubject';
else
    defm = 'phase';
end
g = struct('pairs', [1 2], 'band', [8 12], 'winsec', 2, 'overlap', 0.5, ...
           'nsurr', 1000, 'method', defm, 'seed', 1, 'correction', 'fdr', ...
           'plot', 'on');
if mod(numel(options), 2) ~= 0
    error('pop_nullcoh: optional inputs must be key, value pairs');
end
for k = 1:2:numel(options)
    key = lower(options{k});
    if ~isfield(g, key)
        error('pop_nullcoh: unknown option ''%s''', options{k});
    end
    g.(key) = options{k+1};
end
if iscell(g.pairs)
    g.pairs = labels_to_indices(g.pairs, chanlabels);
end
if isempty(chanlabels)
    chanlabels = cell(1, EEG(1).nbchan);
    for k = 1:EEG(1).nbchan
        chanlabels{k} = sprintf('ch%d', k);
    end
end

if nsets > 1
    indata = {EEG.data};
else
    indata = EEG.data;
end
res = nullcoh(indata, EEG(1).srate, g.pairs, 'band', g.band, ...
    'winsec', g.winsec, 'overlap', g.overlap, 'nsurr', g.nsurr, ...
    'method', g.method, 'seed', g.seed, 'labels', chanlabels, ...
    'correction', g.correction);
res.options = g;
for k = 1:nsets
    EEG(k).etc.nullbaseline = res;
end

% ---- report
if res.exact
    extxt = ' (the whole null set, each arrangement once)';
else
    extxt = '';
end
fprintf('\nNull-baseline coherence, band %g-%g Hz, method %s, %d surrogates%s, %d segments averaged, %d dataset(s)\n', ...
    res.band(1), res.band(2), res.method, res.nsurr, extxt, res.nsegments, res.nsubjects);
if res.exact || strcmp(res.method, 'intersubject')
    fprintf('Smallest attainable p with this null set: %.4f\n', res.min_p);
end
if res.min_p >= res.alpha
    fprintf('That is not below alpha %g, so nothing can be flagged: the floor is descriptive only\n', res.alpha);
end
fprintf('%-16s %9s %9s %9s %10s %8s %9s %12s\n', 'pair', 'observed', 'floor', ...
    'p95', 'corrected', 'z', 'p (raw)', ['p (' res.correction ')']);
for p = 1:numel(res.pairlabels)
    fprintf('%-16s %9.4f %9.4f %9.4f %10.4f %8.2f %9.4f %12.4f\n', res.pairlabels{p}, ...
        res.obs_band(p), res.floor_band(p), res.p95_band(p), ...
        res.corrected_band(p), res.z_band(p), res.p_band(p), res.p_band_corr(p));
end
for p = 1:numel(res.pairlabels)
    f = res.freqs(res.sig_spec(p, :));
    if isempty(f)
        fprintf('%s: no frequency passes %s-corrected p < %g\n', ...
            res.pairlabels{p}, res.correction, res.alpha);
    else
        fprintf('%s: %d frequencies pass %s-corrected p < %g (%g to %g Hz)\n', ...
            res.pairlabels{p}, numel(f), res.correction, res.alpha, min(f), max(f));
    end
end
fprintf('Imaginary part of coherency (absolute value; same-instant mixing of independent sources adds nothing to it on average)\n');
fprintf('%-16s %9s %9s %9s %10s %8s %9s %12s\n', 'pair', 'observed', 'floor', ...
    'p95', 'corrected', 'z', 'p (raw)', ['p (' res.correction ')']);
for p = 1:numel(res.pairlabels)
    fprintf('%-16s %9.4f %9.4f %9.4f %10.4f %8.2f %9.4f %12.4f\n', res.pairlabels{p}, ...
        res.icoh_band(p), res.icoh_floor_band(p), res.icoh_p95_band(p), ...
        res.icoh_corrected_band(p), res.icoh_z_band(p), res.icoh_p_band(p), res.icoh_p_band_corr(p));
end
fprintf('Results stored in EEG.etc.nullbaseline\n');
if (ischar(g.plot) && strcmpi(g.plot, 'on')) || (~ischar(g.plot) && isequal(g.plot, true))
    nullcoh_plot(res);
end

% History: write the channel pairs as indices. EEGLAB's vararg2str flattens
% a P x 2 cell array of labels into one row, which would lose the pairing
% and make the history command run a different analysis.
for k = 1:2:numel(options)
    if strcmpi(options{k}, 'pairs')
        options{k+1} = g.pairs;
    end
end
com = sprintf('EEG = pop_nullcoh(EEG, %s);', vararg2str(options));
end

% =========================================================================
function s = onoff(v)
if v
    s = 'on';
else
    s = 'off';
end
end

% =========================================================================
function pairs = parse_pairs(str, chanlabels)
% '1 2; 3 4' -> [1 2; 3 4];  'O1 O2; F3 F4' -> {'O1' 'O2'; 'F3' 'F4'}
num = typed_numbers(str);
if ~isempty(num)
    if size(num, 2) ~= 2
        error('pop_nullcoh: give channel pairs as two numbers per pair, pairs separated by ;');
    end
    pairs = num;
    return
end
rows = strtrim(strsplit(str, ';'));
rows = rows(~cellfun(@isempty, rows));
pairs = cell(numel(rows), 2);
for r = 1:numel(rows)
    tok = strsplit(rows{r});
    tok = tok(~cellfun(@isempty, tok));
    if numel(tok) ~= 2
        error('pop_nullcoh: each pair needs exactly two channels: ''%s''', rows{r});
    end
    pairs(r, :) = tok;
end
if isempty(chanlabels)
    error('pop_nullcoh: the dataset has no channel labels; give channel indices');
end
end

% =========================================================================
function idx = labels_to_indices(pairs, chanlabels)
idx = zeros(size(pairs));
for k = 1:numel(pairs)
    hit = find(strcmpi(pairs{k}, chanlabels), 1);
    if isempty(hit)
        error('pop_nullcoh: channel label ''%s'' not found', pairs{k});
    end
    idx(k) = hit;
end
end

% =========================================================================
function num = typed_numbers(str)
% Numbers typed into the window, read without evaluating code: only digits,
% signs, decimal points, exponents, spaces, commas, semicolons and brackets
% are accepted; anything else gives [] (0.5.1).
num = [];
if ~ischar(str) || isempty(regexp(str, '^[0-9eE+\-.,;\s\[\]]*$', 'once'))
    return
end
num = str2num(str); %#ok<ST2NM>
end
