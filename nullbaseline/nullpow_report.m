function nullpow_report(res)
% NULLPOW_REPORT  Print a nullpow result to the command window.
%
% Usage:
%   nullpow_report(res)
%
% See also: nullpow, pop_nullpow
%
% Copyright (c) 2026 Jason Almasy. BSD-3-Clause license (see LICENSE).

if res.exact
    extxt = ' (every relabeling)';
else
    extxt = '';
end
fprintf('\nNull-baseline band power, A minus B in dB, %d label shuffles%s\n', res.nperm, extxt);
if isfield(res, 'units')
    fprintf('Units: %s\n', res.units);
end
fprintf('%d %s(s) in A, %d in B; %d channels x %d frequencies (%g to %g Hz) tested, %s correction\n', ...
    res.n_a, res.unit, res.n_b, numel(res.chans), numel(res.freqs), res.freqs(1), res.freqs(end), res.correction);
fprintf('Band %g-%g Hz:\n', res.band(1), res.band(2));
fprintf('%-10s %10s %10s %10s %9s %12s\n', 'channel', 'A (dB)', 'B (dB)', 'A-B (dB)', 'p (raw)', ['p (' res.correction ')']);
for c = 1:numel(res.chans)
    fprintf('%-10s %10.2f %10.2f %10.2f %9.4f %12.4f\n', res.chan_labels{c}, ...
        res.band_a_db(c), res.band_b_db(c), res.band_diff_db(c), res.p_band(c), res.p_band_corr(c));
end
nsig = sum(res.sig(:));
if nsig == 0
    fprintf('No channel and frequency passes %s-corrected p < %g (smallest corrected p %.4f)\n', ...
        res.correction, res.alpha, min(res.p_corr(:)));
else
    fprintf('%d of %d channel-frequency tests pass %s-corrected p < %g:\n', nsig, numel(res.sig), res.correction, res.alpha);
    for c = 1:numel(res.chans)
        f = res.freqs(res.sig(c, :));
        if ~isempty(f)
            fprintf('  %-10s %d frequencies, %g to %g Hz\n', res.chan_labels{c}, numel(f), min(f), max(f));
        end
    end
end
end
