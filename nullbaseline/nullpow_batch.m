function out = nullpow_batch(folder, varargin)
% NULLPOW_BATCH  Band-power label-permutation test for a folder of recordings.
%
% Usage:
%   out = nullpow_batch(folder, 'typesA', {'face'}, 'typesB', {'house'});
%   out = nullpow_batch(folder, 'blocktype', 'task', 'blocklen', 20);
%
% Loads every EEGLAB dataset (*.set) in the folder, runs nullpow on each,
% writes one table (CSV) with a row per recording and channel (the band
% summary), and returns the full results. Needs EEGLAB on the path
% (pop_loadset).
%
% Optional inputs ('key', value):
%   'pattern'   - which files to load {'*.set'}
%   'chans'     - channel indices or a cell array of labels; labels are
%                 looked up in each file {all}
%   'outfile'   - CSV file to write {folder/nullpow_results.csv}; '' for none
%   'typesA', 'typesB', 'blocktype', 'blocklen', 'gap'
%               - how units are labeled (see help nullpow_labels)
%   'freqrange', 'band', 'winsec', 'overlap', 'nperm', 'seed',
%   'correction', 'alpha' - passed to nullpow (see help nullpow)
%
% Output:
%   out.files   - file names, in the order processed
%   out.results - cell array of nullpow result structures, one per file
%   out.table   - cell array, the rows written to the CSV, with a header
%
% Each CSV row carries three band p values: raw, corrected across the
% channels of that recording, and corrected across every row of the batch,
% so screening many recordings at once does not turn a lucky result into a
% finding. The n_freqs_significant column counts the channel-frequency tests that pass in
% that recording (corrected within the recording).
%
% Every row also records the settings that produced it (0.5.2): band,
% frequency range, window, overlap, seed, correction, alpha and plugin
% version.
%
% See also: nullpow, pop_nullpow, nullcoh_batch
%
% Copyright (c) 2026 Jason Almasy. BSD-3-Clause license (see LICENSE).

if nargin < 1
    help nullpow_batch;
    error('nullpow_batch: give the folder that holds the recordings');
end
if ~exist(folder, 'dir')
    error('nullpow_batch: folder not found: %s', folder);
end
if ~exist('pop_loadset', 'file')
    error('nullpow_batch: EEGLAB is not on the path (pop_loadset is needed)');
end

g = struct('pattern', '*.set', 'chans', [], 'outfile', fullfile(folder, 'nullpow_results.csv'));
lab = struct('typesa', {{}}, 'typesb', {{}}, 'blocktype', '', 'blocklen', [], 'gap', 0);
pass = struct('freqrange', [1 40], 'band', [8 12], 'winsec', 2, 'overlap', 0.5, ...
              'nperm', 5000, 'seed', 1, 'correction', 'fdr', 'alpha', 0.05);
if mod(numel(varargin), 2) ~= 0
    error('nullpow_batch: optional inputs must be key, value pairs');
end
for k = 1:2:numel(varargin)
    key = lower(varargin{k});
    if isfield(g, key)
        g.(key) = varargin{k+1};
    elseif isfield(lab, key)
        lab.(key) = varargin{k+1};
    elseif isfield(pass, key)
        pass.(key) = varargin{k+1};
    else
        error('nullpow_batch: unknown option ''%s''', varargin{k});
    end
end
corr = lower(pass.correction);
if isempty(pass.seed)
    seed_txt = 'unseeded';
else
    seed_txt = pass.seed;
end

listing = dir(fullfile(folder, g.pattern));
listing = listing(~[listing.isdir]);
if isempty(listing)
    error('nullpow_batch: no files match %s in %s', g.pattern, folder);
end
files = sort({listing.name});
nfile = numel(files);

header = {'file', 'channel', 'unit', 'n_A', 'n_B', 'nperm', 'band_A_dB', 'band_B_dB', ...
    'band_A_minus_B_dB', 'p_raw', ['p_' corr '_channels'], ['p_' corr '_batch'], ...
    'n_freqs_significant', 'band_low_hz', 'band_high_hz', 'freq_low_hz', 'freq_high_hz', ...
    'winsec', 'overlap', 'seed', 'correction', 'alpha', 'version'};
rows = {};
results = cell(1, nfile);
for f = 1:nfile
    EEG = pop_loadset('filename', files{f}, 'filepath', folder, 'loadmode', 'all');
    labels = chanlabels_of(EEG);
    chans = resolve_chans(g.chans, labels, files{f});
    [units, info] = nullpow_labels(EEG, 'typesA', lab.typesa, 'typesB', lab.typesb, ...
        'blocktype', lab.blocktype, 'blocklen', lab.blocklen, 'gap', lab.gap);
    res = nullpow(double(EEG.data), EEG.srate, units, 'chans', chans, 'labels', labels, ...
        'freqrange', pass.freqrange, 'band', pass.band, 'winsec', pass.winsec, ...
        'overlap', pass.overlap, 'nperm', pass.nperm, 'seed', pass.seed, ...
        'correction', corr, 'alpha', pass.alpha);
    res.units = info;
    results{f} = res;
    fprintf('nullpow_batch: %s, %s\n', files{f}, info);
    for c = 1:numel(res.chans)
        rows(end+1, :) = {files{f}, res.chan_labels{c}, res.unit, res.n_a, res.n_b, ...
            res.nperm, res.band_a_db(c), res.band_b_db(c), res.band_diff_db(c), ...
            res.p_band(c), res.p_band_corr(c), NaN, sum(res.sig(c, :)), ...
            pass.band(1), pass.band(2), pass.freqrange(1), pass.freqrange(2), ...
            pass.winsec, pass.overlap, seed_txt, corr, pass.alpha, res.version}; %#ok<AGROW>
    end
end
praw = cell2mat(rows(:, 10))';
pall = adjust_all(praw, corr);
for r = 1:size(rows, 1)
    rows{r, 12} = pall(r);
end

table = [header; rows];
if ~isempty(g.outfile)
    write_csv(g.outfile, table);
    fprintf('nullpow_batch: %d row(s) written to %s\n', size(rows, 1), g.outfile);
end
out = struct('files', {files}, 'results', {results}, 'table', {table});
end

% =========================================================================
function labels = chanlabels_of(EEG)
if isfield(EEG, 'chanlocs') && ~isempty(EEG.chanlocs) && isfield(EEG.chanlocs, 'labels')
    labels = {EEG.chanlocs.labels};
else
    labels = arrayfun(@(k) sprintf('ch%d', k), 1:EEG.nbchan, 'UniformOutput', false);
end
end

% =========================================================================
function idx = resolve_chans(chans, labels, fname)
if isempty(chans)
    idx = 1:numel(labels);
    return
end
if ~iscell(chans)
    idx = chans(:)';
    if any(idx < 1) || any(idx > numel(labels))
        error('nullpow_batch: channel index out of range in %s', fname);
    end
    return
end
idx = zeros(1, numel(chans));
for k = 1:numel(chans)
    hit = find(strcmpi(chans{k}, labels), 1);
    if isempty(hit)
        error('nullpow_batch: channel ''%s'' not found in %s', chans{k}, fname);
    end
    idx(k) = hit;
end
end

% =========================================================================
function q = adjust_all(p, correction)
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
    error('nullpow_batch: cannot write %s', fname);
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
