function [labels, info] = nullpow_labels(EEG, varargin)
% NULLPOW_LABELS  Condition labels for nullpow, read from an EEGLAB dataset.
%
% Usage:
%   [labels, info] = nullpow_labels(EEG, 'typesA', {'face'}, 'typesB', {'house'});
%   [labels, info] = nullpow_labels(EEG, 'blocktype', 'task', 'blocklen', 20);
%
% Epoched dataset: each epoch is labeled by the event that time-locks it
% (the event at latency 0). Epochs whose time-locking event is in typesA
% get 1, in typesB get 2, any other epoch 0 (left out).
%
% Continuous dataset, two ways:
%   'typesA'/'typesB' with 'blocklen' - every event of a type in typesA
%       starts an A interval of blocklen seconds, typesB a B interval.
%   'blocktype' with 'blocklen' - every event of that type starts a block
%       (condition A) of blocklen seconds; the time between blocks, and
%       before the first and after the last, is cut into pieces of blocklen
%       seconds that are condition B (rest). Leftover pieces shorter than
%       blocklen are dropped. 'gap' seconds {0} are left out on each side
%       of every block, so a rest piece does not hold the block's onset or
%       offset response.
% Intervals that run past the end of the recording, or overlap an earlier
% interval, are dropped as units.
%
% Rest never holds task (0.5.1). With 'blocktype', a block that is dropped
% as a unit (it overlaps an earlier block, or runs past the end) is still
% task: rest pieces are cut only from the time outside every block, kept or
% dropped, widened by 'gap'. An interval of any kind that holds an EEGLAB
% 'boundary' event (a cut in the recording) is dropped. The info text says
% how many intervals were dropped and why.
%
% Outputs:
%   labels - epoched: one entry per epoch (1, 2 or 0); continuous: an
%            M x 3 matrix [start_s end_s condition] for nullpow
%   info   - text describing what was found, for the report
%
% See also: nullpow, pop_nullpow, nullpow_batch
%
% Copyright (c) 2026 Jason Almasy. BSD-3-Clause license (see LICENSE).

g = struct('typesa', {{}}, 'typesb', {{}}, 'blocktype', '', 'blocklen', [], 'gap', 0);
if mod(numel(varargin), 2) ~= 0
    error('nullpow_labels: optional inputs must be key, value pairs');
end
for k = 1:2:numel(varargin)
    key = lower(varargin{k});
    if ~isfield(g, key)
        error('nullpow_labels: unknown option ''%s''', varargin{k});
    end
    g.(key) = varargin{k+1};
end
g.typesa = as_cellstr(g.typesa);
g.typesb = as_cellstr(g.typesb);

if EEG.trials > 1
    % ---- epoched: label each epoch by its time-locking event
    if isempty(g.typesa) || isempty(g.typesb)
        error('nullpow_labels: epoched data needs typesA and typesB');
    end
    labels = zeros(1, EEG.trials);
    for e = 1:EEG.trials
        t = lock_type(EEG, e);
        if any(strcmp(t, g.typesa))
            labels(e) = 1;
        elseif any(strcmp(t, g.typesb))
            labels(e) = 2;
        end
    end
    info = sprintf('%d epochs in A (%s), %d in B (%s), %d left out', ...
        sum(labels == 1), strjoin(g.typesa, ' '), sum(labels == 2), ...
        strjoin(g.typesb, ' '), sum(labels == 0));
    return
end

% ---- continuous
if isempty(g.blocklen) || g.blocklen <= 0
    error('nullpow_labels: continuous data needs blocklen (seconds)');
end
dur = EEG.pnts / EEG.srate;
types = event_types(EEG);
if isempty(EEG.event)
    error('nullpow_labels: the dataset has no events');
end
lat_s = ([EEG.event.latency] - 1) / EEG.srate;
if ~isnumeric(g.gap) || ~isscalar(g.gap) || ~isfinite(g.gap) || g.gap < 0
    error('nullpow_labels: gap must be 0 or a positive number of seconds');
end
bnd = lat_s(strcmpi(types, 'boundary'));     % cuts in the recording
iv = zeros(0, 3);
ndrop_task = 0;
if ~isempty(g.blocktype)
    onsets = sort(lat_s(strcmp(types, char(g.blocktype))));
    if isempty(onsets)
        error('nullpow_labels: no event of type ''%s'' found', char(g.blocktype));
    end
    allblocks = [onsets(:) onsets(:) + g.blocklen];     % every block is task time
    blocks = allblocks(allblocks(:, 2) <= dur, :);
    blocks = drop_overlaps(blocks);
    ndrop_task = size(allblocks, 1) - size(blocks, 1);
    iv = [blocks ones(size(blocks, 1), 1)];
    % rest pieces: only from time outside EVERY block (kept or dropped),
    % widened by the gap, so no rest piece can hold task
    busy = merge_spans([allblocks(:, 1) - g.gap, min(dur, allblocks(:, 2)) + g.gap]);
    edges = [0; reshape(busy', [], 1); dur];
    edges = reshape(edges, 2, [])';            % rows: [free_start free_end]
    for r = 1:size(edges, 1)
        a = max(0, edges(r, 1)); b = min(dur, edges(r, 2));
        n = floor((b - a) / g.blocklen + 1e-9);
        for k = 1:n
            s = a + (k - 1) * g.blocklen;
            iv(end+1, :) = [s s + g.blocklen 2]; %#ok<AGROW>
        end
    end
    [iv, ndrop_bnd] = drop_boundaries(iv, bnd);
    info = sprintf('%d blocks of %g s (%s), %d rest pieces of %g s', ...
        sum(iv(:, 3) == 1), g.blocklen, char(g.blocktype), sum(iv(:, 3) == 2), g.blocklen);
    if ndrop_task > 0
        info = sprintf('%s; %d block(s) dropped as units (overlap or past the end) and kept out of rest', info, ndrop_task);
    end
    if ndrop_bnd > 0
        info = sprintf('%s; %d interval(s) dropped for holding a boundary event', info, ndrop_bnd);
    end
elseif ~isempty(g.typesa) && ~isempty(g.typesb)
    for cnd = 1:2
        if cnd == 1, tl = g.typesa; else, tl = g.typesb; end
        on = lat_s(ismember(types, tl));
        iv = [iv; on(:) on(:) + g.blocklen cnd * ones(numel(on), 1)]; %#ok<AGROW>
    end
    iv = iv(iv(:, 2) <= dur, :);
    [~, o] = sort(iv(:, 1));
    iv = iv(o, :);
    keep = true(size(iv, 1), 1);
    last_end = -inf;
    for r = 1:size(iv, 1)
        if iv(r, 1) < last_end
            keep(r) = false;
        else
            last_end = iv(r, 2);
        end
    end
    ndrop_task = sum(~keep);
    iv = iv(keep, :);
    [iv, ndrop_bnd] = drop_boundaries(iv, bnd);
    info = sprintf('%d intervals of %g s in A (%s), %d in B (%s)', sum(iv(:, 3) == 1), ...
        g.blocklen, strjoin(g.typesa, ' '), sum(iv(:, 3) == 2), strjoin(g.typesb, ' '));
    if ndrop_task > 0
        info = sprintf('%s; %d interval(s) dropped for overlapping an earlier one', info, ndrop_task);
    end
    if ndrop_bnd > 0
        info = sprintf('%s; %d interval(s) dropped for holding a boundary event', info, ndrop_bnd);
    end
else
    error('nullpow_labels: continuous data needs blocktype, or typesA and typesB, with blocklen');
end
[~, o] = sort(iv(:, 1));
labels = iv(o, :);
end

% =========================================================================
function c = as_cellstr(v)
if isempty(v)
    c = {};
elseif ischar(v)
    c = strtrim(strsplit(v, {' ', ','}));
    c = c(~cellfun(@isempty, c));
elseif isnumeric(v)
    c = arrayfun(@num2str, v, 'UniformOutput', false);
else
    c = cellfun(@to_str, v, 'UniformOutput', false);
end
end

function s = to_str(v)
if ischar(v), s = v; else, s = num2str(v); end
end

function types = event_types(EEG)
types = cell(1, numel(EEG.event));
for k = 1:numel(EEG.event)
    types{k} = to_str(EEG.event(k).type);
end
end

function t = lock_type(EEG, e)
% The type of the event at latency 0 in epoch e ('' when none).
t = '';
ep = EEG.epoch(e);
lat = ep.eventlatency;
typ = ep.eventtype;
if ~iscell(lat), lat = {lat}; typ = {typ}; end
for k = 1:numel(lat)
    if abs(lat{k}) < 1e-6
        t = to_str(typ{k});
        return
    end
end
end

function b = drop_overlaps(b)
keep = true(size(b, 1), 1);
last_end = -inf;
for r = 1:size(b, 1)
    if b(r, 1) < last_end
        keep(r) = false;
    else
        last_end = b(r, 2);
    end
end
b = b(keep, :);
end

function m = merge_spans(sp)
% Union of [start end] spans as non-overlapping rows, in time order.
[~, o] = sort(sp(:, 1));
sp = sp(o, :);
m = sp(1, :);
for r = 2:size(sp, 1)
    if sp(r, 1) <= m(end, 2)
        m(end, 2) = max(m(end, 2), sp(r, 2));
    else
        m(end+1, :) = sp(r, :); %#ok<AGROW>
    end
end
end

function [iv, ndrop] = drop_boundaries(iv, bnd)
% Remove intervals with a boundary event strictly inside them.
keep = true(size(iv, 1), 1);
for r = 1:size(iv, 1)
    if any(bnd > iv(r, 1) & bnd < iv(r, 2))
        keep(r) = false;
    end
end
ndrop = sum(~keep);
iv = iv(keep, :);
end
