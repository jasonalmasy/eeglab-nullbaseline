function out = nullcoh_batch(folder, varargin)
% NULLCOH_BATCH  Null-baseline coherence for a whole folder of recordings.
%
% Usage:
%   out = nullcoh_batch(folder);
%   out = nullcoh_batch(folder, 'key', value, ...);
%
% Loads every EEGLAB dataset (*.set) in the folder, runs nullcoh on each,
% writes one table (CSV) with a row per recording and channel pair, and
% returns the same results. Needs EEGLAB on the path (pop_loadset).
%
% Inputs:
%   folder    - folder that holds the .set files
%
% Optional inputs ('key', value):
%   'pattern' - which files to load {'*.set'}
%   'pairs'   - P x 2 channel indices or a P x 2 cell array of labels,
%               e.g. {'O1' 'O2'; 'F3' 'F4'}; labels are looked up in each
%               file, so recordings may order their channels differently
%               {[1 2]}
%   'mode'    - 'each': each recording tested against its own surrogates
%               (phase, shift or pseudo); 'pooled': the recordings are
%               treated as subjects and tested together with inter-subject
%               surrogates (3 or more files) {'each'}
%   'outfile' - CSV file to write {folder/nullcoh_results.csv}; '' for none
%   'plot'    - 'on' to draw one figure per recording (or one for pooled)
%               {'off'}
%   'band', 'winsec', 'overlap', 'nsurr', 'method', 'seed', 'correction',
%   'alpha', 'scale', 'maxlag' - passed to nullcoh (see help nullcoh);
%               defaults are the same
%
% Every CSV row also records the settings that produced it (0.5.2): band,
% window, overlap, Welch segments, seed, scaling, maximum lag, correction,
% alpha and plugin version, so a row can be reproduced on its own.
%
% Output:
%   out.files   - file names, in the order processed
%   out.results - cell array of nullcoh result structures, one per file
%                 ('each') or one in all ('pooled')
%   out.table   - cell array, the rows written to the CSV, with a header
%
% In 'each' mode the CSV carries three p values per row: raw, corrected
% across the pairs of that recording, and corrected across every row of the
% batch (all recordings and pairs), so screening many recordings at once
% does not turn a lucky result into a finding. The last four columns give
% the imaginary part of coherency (absolute value): observed, floor, raw p
% and p corrected across the pairs of that recording.
%
% See also: nullcoh, pop_nullcoh, nullcoh_plot
%
% Copyright (c) 2026 Jason Almasy. BSD-3-Clause license (see LICENSE).

if nargin < 1
    help nullcoh_batch;
    error('nullcoh_batch: give the folder that holds the recordings');
end
if ~exist(folder, 'dir')
    error('nullcoh_batch: folder not found: %s', folder);
end
if ~exist('pop_loadset', 'file')
    error('nullcoh_batch: EEGLAB is not on the path (pop_loadset is needed)');
end

g = struct('pattern', '*.set', 'pairs', [1 2], 'mode', 'each', ...
           'outfile', fullfile(folder, 'nullcoh_results.csv'), 'plot', 'off');
pass = struct('band', [8 12], 'winsec', 2, 'overlap', 0.5, 'nsurr', 1000, ...
              'method', '', 'seed', 1, 'correction', 'fdr', 'alpha', 0.05, ...
              'scale', '', 'maxlag', []);
if mod(numel(varargin), 2) ~= 0
    error('nullcoh_batch: optional inputs must be key, value pairs');
end
for k = 1:2:numel(varargin)
    key = lower(varargin{k});
    if isfield(g, key)
        g.(key) = varargin{k+1};
    elseif isfield(pass, key)
        pass.(key) = varargin{k+1};
    else
        error('nullcoh_batch: unknown option ''%s''', varargin{k});
    end
end
mode = lower(g.mode);
if ~any(strcmp(mode, {'each', 'pooled'}))
    error('nullcoh_batch: mode must be ''each'' or ''pooled''');
end
corr = lower(pass.correction);

listing = dir(fullfile(folder, g.pattern));
listing = listing(~[listing.isdir]);
if isempty(listing)
    error('nullcoh_batch: no files match %s in %s', g.pattern, folder);
end
files = sort({listing.name});
nfile = numel(files);

% ---- load every recording
sets = cell(1, nfile);
for f = 1:nfile
    EEG = pop_loadset('filename', files{f}, 'filepath', folder, 'loadmode', 'all');
    sets{f} = EEG;
    fprintf('nullcoh_batch: loaded %s (%d channels, %g Hz, %d trial(s))\n', ...
        files{f}, EEG.nbchan, EEG.srate, EEG.trials);
end

nvopts = {'band', pass.band, 'winsec', pass.winsec, 'overlap', pass.overlap, ...
    'nsurr', pass.nsurr, 'seed', pass.seed, 'correction', corr, 'alpha', pass.alpha};
if ~isempty(pass.method)
    nvopts = [nvopts {'method', pass.method}];
end
if ~isempty(pass.scale)
    nvopts = [nvopts {'scale', pass.scale}];
end
if ~isempty(pass.maxlag)
    nvopts = [nvopts {'maxlag', pass.maxlag}];
end

header = {'file', 'pair', 'method', 'nsurr', 'observed', 'floor', 'p95', ...
    'corrected', 'z', 'p_raw', ['p_' corr '_pairs'], ['p_' corr '_batch'], ...
    'n_freqs_significant', 'icoh_observed', 'icoh_floor', 'icoh_p_raw', ...
    ['icoh_p_' corr '_pairs'], 'band_low_hz', 'band_high_hz', 'winsec', 'overlap', ...
    'nsegments', 'seed', 'scale', 'maxlag_samples', 'correction', 'alpha', 'version'};
rows = {};
results = {};
switch mode
    case 'each'
        for f = 1:nfile
            EEG = sets{f};
            labels = chanlabels_of(EEG);
            pairs = resolve_pairs(g.pairs, labels, files{f});
            res = nullcoh(double(EEG.data), EEG.srate, pairs, nvopts{:}, 'labels', labels);
            results{f} = res; %#ok<AGROW>
            for p = 1:numel(res.pairlabels)
                rows(end+1, :) = row_of(files{f}, res, p); %#ok<AGROW>
            end
            if strcmpi(g.plot, 'on')
                fig = nullcoh_plot(res);
                set(fig, 'name', ['Null-baseline coherence: ' files{f}]);
            end
        end
        % correction across every row of the batch
        praw = cell2mat(rows(:, 10))';
        pall = adjust_all(praw, corr);
        for r = 1:size(rows, 1)
            rows{r, 12} = pall(r);
        end
    case 'pooled'
        if nfile < 3
            error('nullcoh_batch: pooled mode needs at least three recordings');
        end
        srates = cellfun(@(e) e.srate, sets);
        if any(srates ~= srates(1))
            error('nullcoh_batch: pooled mode needs one sampling rate across files');
        end
        % the channels the pairs use, in one order shared by every file
        p1 = resolve_pairs(g.pairs, chanlabels_of(sets{1}), files{1});
        uch = [];
        pidx = zeros(size(p1));
        for k = 1:numel(p1)          % first-appearance order, works in Octave too
            hit = find(uch == p1(k), 1);
            if isempty(hit)
                uch(end+1) = p1(k); %#ok<AGROW>
                hit = numel(uch);
            end
            pidx(k) = hit;
        end
        l1 = chanlabels_of(sets{1});
        plabels = l1(uch);
        data = cell(1, nfile);
        for f = 1:nfile
            if iscell(g.pairs)
                fp = resolve_pairs(plabels(:), chanlabels_of(sets{f}), files{f});
            else
                fp = resolve_pairs(uch(:), chanlabels_of(sets{f}), files{f});
            end
            data{f} = double(sets{f}.data(fp(:), :, :));
        end
        res = nullcoh(data, srates(1), pidx, nvopts{:}, 'labels', plabels);
        results{1} = res;
        name = sprintf('all %d files (pooled)', nfile);
        for p = 1:numel(res.pairlabels)
            rows(end+1, :) = row_of(name, res, p); %#ok<AGROW>
            rows{end, 12} = rows{end, 11};
        end
        if strcmpi(g.plot, 'on')
            nullcoh_plot(res);
        end
end

table = [header; rows];
if ~isempty(g.outfile)
    write_csv(g.outfile, table);
    fprintf('nullcoh_batch: %d row(s) written to %s\n', size(rows, 1), g.outfile);
end
out = struct('files', {files}, 'results', {results}, 'table', {table});
end

% =========================================================================
function r = row_of(name, res, p)
r = {name, res.pairlabels{p}, res.method, res.nsurr, res.obs_band(p), ...
     res.floor_band(p), res.p95_band(p), res.corrected_band(p), res.z_band(p), ...
     res.p_band(p), res.p_band_corr(p), NaN, sum(res.sig_spec(p, :)), ...
     res.icoh_band(p), res.icoh_floor_band(p), res.icoh_p_band(p), ...
     res.icoh_p_band_corr(p), res.band(1), res.band(2), res.winsec, res.overlap, ...
     res.nsegments, seed_of(res), res.scale, res.maxlag, res.correction, res.alpha, res.version};
end

% =========================================================================
function v = seed_of(res)
if isempty(res.seed)
    v = 'unseeded';
else
    v = res.seed;
end
end

% =========================================================================
function labels = chanlabels_of(EEG)
if isfield(EEG, 'chanlocs') && ~isempty(EEG.chanlocs) && isfield(EEG.chanlocs, 'labels')
    labels = {EEG.chanlocs.labels};
else
    labels = cell(1, EEG.nbchan);
    for k = 1:EEG.nbchan
        labels{k} = sprintf('ch%d', k);
    end
end
end

% =========================================================================
function idx = resolve_pairs(pairs, labels, fname)
if ~iscell(pairs)
    idx = pairs;
    if any(idx(:) < 1) || any(idx(:) > numel(labels))
        error('nullcoh_batch: channel index out of range in %s', fname);
    end
    return
end
idx = zeros(size(pairs));
for k = 1:numel(pairs)
    hit = find(strcmpi(pairs{k}, labels), 1);
    if isempty(hit)
        error('nullcoh_batch: channel ''%s'' not found in %s', pairs{k}, fname);
    end
    idx(k) = hit;
end
end

% =========================================================================
function q = adjust_all(p, correction)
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
    error('nullcoh_batch: cannot write %s', fname);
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
