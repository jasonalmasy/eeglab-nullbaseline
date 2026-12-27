function [EEG, com] = pop_nullpow(EEG, varargin)
% POP_NULLPOW  Band power, condition A against B, by label permutation
% (EEGLAB pop-up function).
%
% Usage:
%   >> [EEG, com] = pop_nullpow(EEG);                % pop-up window
%   >> [EEG, com] = pop_nullpow(EEG, 'key', value, ...);
%
% Epoched data: each epoch is one unit, labeled by its time-locking event.
%   >> EEG = pop_nullpow(EEG, 'typesA', {'face'}, 'typesB', {'house'});
% Continuous data: blocks against the rest between them, or two event types.
%   >> EEG = pop_nullpow(EEG, 'blocktype', 'task', 'blocklen', 20);
%   >> EEG = pop_nullpow(EEG, 'typesA', {'eyesclosed'}, 'typesB', {'eyesopen'}, 'blocklen', 30);
%
% Optional inputs ('key', value):
%   'typesA', 'typesB' - event types of condition A and B (cell or text)
%   'blocktype' - continuous data: event type that starts each block (A);
%               the rest between blocks is cut into pieces of the same
%               length (B)
%   'blocklen'  - continuous data: block length in seconds
%   'gap'       - seconds left out on each side of a block {0}
%   'freqrange' - [fmin fmax] Hz tested {[1 40]}
%   'band'      - [fmin fmax] Hz for the band summary {[8 12]}
%   'chans'     - channel indices or a cell array of labels {all}
%   'winsec', 'overlap', 'nperm', 'seed', 'correction', 'alpha'
%               - passed to nullpow (see help nullpow)
%   'plot'      - 'on' or 'off': map of dB difference with the FDR hits {'on'}
%
% Outputs:
%   EEG - the dataset, with results in EEG.etc.nullbaseline_power (the
%         output structure of nullpow, plus the options used)
%   com - history string
%
% See also: nullpow, nullpow_labels, nullpow_batch, pop_nullcoh
%
% Copyright (c) 2026 Jason Almasy. BSD-3-Clause license (see LICENSE).

com = '';
if nargin < 1
    help pop_nullpow;
    return
end
if isempty(EEG) || ~isfield(EEG, 'data') || isempty(EEG(1).data)
    error('pop_nullpow: the dataset is empty');
end
if numel(EEG) > 1
    error('pop_nullpow: run one dataset at a time (nullpow_batch runs a folder)');
end
chanlabels = {};
if isfield(EEG, 'chanlocs') && ~isempty(EEG.chanlocs) && isfield(EEG.chanlocs, 'labels')
    chanlabels = {EEG.chanlocs.labels};
end
corrlist = {'fdr', 'bonferroni', 'none'};

if nargin < 2
    % ---- pop-up window
    types = {};
    if isfield(EEG, 'event') && ~isempty(EEG.event)
        types = unique(cellfun(@to_str, {EEG.event.type}, 'UniformOutput', false));
    end
    hint = sprintf('Event types: %s', strjoin(types, ' '));
    if numel(hint) > 120
        hint = [hint(1:117) '...'];
    end
    if EEG.trials > 1
        modetxt = 'Epoched: each epoch is one unit, labeled by its time-locking event';
    else
        modetxt = 'Continuous: give a block event type, or types A and B, with a length';
    end
    uilist = { ...
        { 'style' 'text' 'string' modetxt } ...
        { 'style' 'text' 'string' hint } ...
        { 'style' 'text' 'string' 'Condition A event types' } ...
        { 'style' 'edit' 'string' '' } ...
        { 'style' 'text' 'string' 'Condition B event types' } ...
        { 'style' 'edit' 'string' '' } ...
        { 'style' 'text' 'string' 'Continuous: block event type (rest = B)' } ...
        { 'style' 'edit' 'string' '' } ...
        { 'style' 'text' 'string' 'Continuous: block length (s)' } ...
        { 'style' 'edit' 'string' '' } ...
        { 'style' 'text' 'string' 'Frequencies tested in Hz [min max]' } ...
        { 'style' 'edit' 'string' '1 40' } ...
        { 'style' 'text' 'string' 'Band for the summary in Hz [min max]' } ...
        { 'style' 'edit' 'string' '8 12' } ...
        { 'style' 'text' 'string' 'Channels (indices or labels, blank = all)' } ...
        { 'style' 'edit' 'string' '' } ...
        { 'style' 'text' 'string' 'Number of label shuffles' } ...
        { 'style' 'edit' 'string' '5000' } ...
        { 'style' 'text' 'string' 'Random seed (blank = unseeded)' } ...
        { 'style' 'edit' 'string' '1' } ...
        { 'style' 'text' 'string' 'Correction across channels and frequencies' } ...
        { 'style' 'popupmenu' 'string' 'False discovery rate (Benjamini-Hochberg)|Bonferroni|None' 'value' 1 } ...
        { 'style' 'checkbox' 'string' 'Plot the difference map' 'value' 1 } };
    geometry = { [1] [1] [2 1] [2 1] [2 1] [2 1] [2 1] [2 1] [2 1] [2 1] [2 1] [2 1] [1] };
    result = inputgui('geometry', geometry, 'uilist', uilist, ...
        'title', 'Null-baseline band power -- pop_nullpow()', ...
        'helpcom', 'pophelp(''pop_nullpow'');');
    if isempty(result)
        return
    end
    options = {};
    if ~isempty(strtrim(result{1})), options = [options {'typesA', words(result{1})}]; end
    if ~isempty(strtrim(result{2})), options = [options {'typesB', words(result{2})}]; end
    if ~isempty(strtrim(result{3})), options = [options {'blocktype', strtrim(result{3})}]; end
    if ~isempty(strtrim(result{4})), options = [options {'blocklen', str2double(result{4})}]; end
    options = [options {'freqrange', typed_numbers(result{5}), 'band', typed_numbers(result{6})}];
    if ~isempty(strtrim(result{7}))
        num = typed_numbers(result{7});
        if isempty(num), num = words(result{7}); end
        options = [options {'chans', num}];
    end
    options = [options {'nperm', str2double(result{8}), 'seed', typed_numbers(result{9}), ...
        'correction', corrlist{result{10}}, 'plot', onoff(result{11})}];
else
    options = varargin;
end

% ---- defaults, then user options
lab = struct('typesa', {{}}, 'typesb', {{}}, 'blocktype', '', 'blocklen', [], 'gap', 0);
g = struct('freqrange', [1 40], 'band', [8 12], 'chans', [], 'winsec', 2, ...
           'overlap', 0.5, 'nperm', 5000, 'seed', 1, 'correction', 'fdr', ...
           'alpha', 0.05, 'plot', 'on');
if mod(numel(options), 2) ~= 0
    error('pop_nullpow: optional inputs must be key, value pairs');
end
for k = 1:2:numel(options)
    key = lower(options{k});
    if isfield(lab, key)
        lab.(key) = options{k+1};
    elseif isfield(g, key)
        g.(key) = options{k+1};
    else
        error('pop_nullpow: unknown option ''%s''', options{k});
    end
end
if iscell(g.chans)
    g.chans = labels_to_indices(g.chans, chanlabels);
end
if isempty(chanlabels)
    chanlabels = arrayfun(@(c) sprintf('ch%d', c), 1:EEG.nbchan, 'UniformOutput', false);
end

[labels, info] = nullpow_labels(EEG, 'typesA', lab.typesa, 'typesB', lab.typesb, ...
    'blocktype', lab.blocktype, 'blocklen', lab.blocklen, 'gap', lab.gap);
res = nullpow(double(EEG.data), EEG.srate, labels, 'freqrange', g.freqrange, ...
    'band', g.band, 'chans', g.chans, 'winsec', g.winsec, 'overlap', g.overlap, ...
    'nperm', g.nperm, 'seed', g.seed, 'labels', chanlabels, ...
    'correction', g.correction, 'alpha', g.alpha);
res.units = info;
res.options = struct('labels', lab, 'test', g);
EEG.etc.nullbaseline_power = res;

nullpow_report(res);
fprintf('Results stored in EEG.etc.nullbaseline_power\n');
if (ischar(g.plot) && strcmpi(g.plot, 'on')) || (~ischar(g.plot) && isequal(g.plot, true))
    nullpow_plot(res);
end

for k = 1:2:numel(options)
    if strcmpi(options{k}, 'chans')
        options{k+1} = g.chans;      % history as indices
    end
end
com = sprintf('EEG = pop_nullpow(EEG, %s);', vararg2str(options));
end

% =========================================================================
function s = onoff(v)
if v, s = 'on'; else, s = 'off'; end
end

function c = words(str)
c = strtrim(strsplit(str, {' ', ','}));
c = c(~cellfun(@isempty, c));
end

function s = to_str(v)
if ischar(v), s = v; else, s = num2str(v); end
end

function idx = labels_to_indices(names, chanlabels)
idx = zeros(1, numel(names));
for k = 1:numel(names)
    hit = find(strcmpi(names{k}, chanlabels), 1);
    if isempty(hit)
        error('pop_nullpow: channel label ''%s'' not found', names{k});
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
