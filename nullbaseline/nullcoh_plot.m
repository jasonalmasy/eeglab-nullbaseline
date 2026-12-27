function fig = nullcoh_plot(res, pairsel, measure)
% NULLCOH_PLOT  Observed coherence spectrum against the surrogate null.
%
% Usage:
%   nullcoh_plot(res);            % every pair in the results
%   nullcoh_plot(res, [1 3]);     % pairs 1 and 3 only
%   nullcoh_plot(EEG);            % results stored by pop_nullcoh
%   nullcoh_plot(res, [], 'icoh'); % imaginary part of coherency instead
%   fig = nullcoh_plot(...);      % returns the figure handle
%
% One panel per channel pair: the observed coherence spectrum (blue), the
% surrogate floor, which is the mean surrogate spectrum (gray), and the
% surrogate 95th percentile (orange, dashed). The analysis band is shaded,
% and the panel title gives the pair and its band p value, raw and
% corrected across pairs. Black squares along the top mark frequencies whose
% p value survives the correction for testing many frequencies at once
% (res.sig_spec), so a single lucky spike above the dashed line is not
% read as a finding.
%
% With 'icoh' the same panel is drawn for the absolute imaginary part of
% coherency against its own surrogate floor and 95th percentile. Same-instant
% mixing of independent sources (volume conduction, a shared reference)
% adds nothing to it on average.
%
% Inputs:
%   res     - output structure of nullcoh, or an EEGLAB dataset that holds
%             it in EEG.etc.nullbaseline
%   pairsel - indices of the pairs to plot {all}
%   measure - 'coh' (magnitude-squared coherence) or 'icoh' (absolute
%             imaginary part of coherency) {'coh'}
%
% See also: nullcoh, pop_nullcoh
%
% Copyright (c) 2026 Jason Almasy. BSD-3-Clause license (see LICENSE).

if nargin < 1
    help nullcoh_plot;
    error('nullcoh_plot: give the output of nullcoh or a dataset processed by pop_nullcoh');
end
if isstruct(res) && isfield(res, 'etc') && ~isfield(res, 'obs_spec')
    if ~isfield(res(1).etc, 'nullbaseline')
        error('nullcoh_plot: the dataset has no results; run pop_nullcoh first');
    end
    res = res(1).etc.nullbaseline;
end
if ~isstruct(res) || ~isfield(res, 'obs_spec') || ~isfield(res, 'p95_spec')
    error('nullcoh_plot: input is not a nullcoh result');
end
npair = size(res.obs_spec, 1);
if nargin < 2 || isempty(pairsel)
    pairsel = 1:npair;
end
if any(pairsel < 1 | pairsel > npair | pairsel ~= round(pairsel))
    error('nullcoh_plot: pair indices must be between 1 and %d', npair);
end

% show up to twice the top of the band (at least 45 Hz), never past Nyquist
if nargin < 3 || isempty(measure)
    measure = 'coh';
end
measure = lower(measure);
if ~any(strcmp(measure, {'coh', 'icoh'}))
    error('nullcoh_plot: measure must be ''coh'' or ''icoh''');
end
if strcmp(measure, 'icoh')
    if ~isfield(res, 'icoh_spec')
        error('nullcoh_plot: these results have no imaginary coherency; rerun nullcoh');
    end
    S = struct('obs', abs(res.icoh_spec), 'floor', res.icoh_floor_spec, ...
        'p95', res.icoh_p95_spec, 'sig', res.icoh_sig_spec, ...
        'p', res.icoh_p_band, 'pc', res.icoh_p_band_corr);
    ylab = '|Imaginary coherency|';
    figname = 'Null-baseline imaginary coherency';
else
    S = struct('obs', res.obs_spec, 'floor', res.floor_spec, 'p95', res.p95_spec, ...
        'sig', [], 'p', res.p_band, 'pc', []);
    if isfield(res, 'sig_spec')
        S.sig = res.sig_spec;
    end
    if isfield(res, 'p_band_corr')
        S.pc = res.p_band_corr;
    end
    ylab = 'Coherence';
    figname = 'Null-baseline coherence';
end
fmax = min(res.srate / 2, max(45, 2 * res.band(2)));
keep = res.freqs(:)' <= fmax;
f = res.freqs(keep);
f = f(:)';

blue   = [0.00 0.33 0.71];
gray   = [0.45 0.45 0.45];
orange = [0.85 0.37 0.01];

n = numel(pairsel);
ncol = ceil(sqrt(n));
nrow = ceil(n / ncol);
fig = figure('name', figname, 'color', 'w', ...
    'position', [100 100 min(1500, 480 * ncol) min(900, 400 * nrow)]);
for k = 1:n
    p = pairsel(k);
    subplot(nrow, ncol, k);
    hold on;
    patch([res.band(1) res.band(2) res.band(2) res.band(1)], [0 0 1.05 1.05], ...
        [0.92 0.92 0.92], 'edgecolor', 'none');
    h95  = plot(f, S.p95(p, keep), '--', 'color', orange, 'linewidth', 1.2);
    hflr = plot(f, S.floor(p, keep), '-', 'color', gray, 'linewidth', 1.2);
    hobs = plot(f, S.obs(p, keep), '-', 'color', blue, 'linewidth', 1.8);
    hsig = [];
    if ~isempty(S.sig)
        sig = S.sig(p, keep);
        if any(sig)
            hsig = plot(f(sig), 1.02 * ones(1, sum(sig)), 'ks', 'markersize', 3, ...
                'markerfacecolor', 'k');
        end
    end
    hold off;
    xlim([f(1) f(end)]);
    ylim([0 1.05]);
    box on;
    xlabel('Frequency (Hz)');
    ylabel(ylab);
    if ~isempty(S.pc) && npair > 1 && ~strcmp(res.correction, 'none')
        ptxt = sprintf('p = %.3g (%s %.3g)', S.p(p), res.correction, S.pc(p));
    else
        ptxt = sprintf('p = %.3g', S.p(p));
    end
    title({res.pairlabels{p}, sprintf('%g-%g Hz band: %s', res.band(1), res.band(2), ptxt)}, ...
        'fontsize', 10, 'fontweight', 'normal');
    hl = [hobs hflr h95];
    names = {'Observed', 'Surrogate floor (mean)', 'Surrogate 95th percentile'};
    if ~isempty(hsig)
        hl(end+1) = hsig; %#ok<AGROW>
        names{end+1} = sprintf('Corrected p < %g (%s)', res.alpha, res.correction); %#ok<AGROW>
    end
    if k == 1 || ~isempty(hsig)
        lg = legend(hl, names, 'location', 'best');
        set(lg, 'fontsize', 8);
    end
end
if nargout == 0
    clear fig
end
end
