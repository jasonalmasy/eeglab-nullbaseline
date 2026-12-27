function fig = nullpow_plot(res)
% NULLPOW_PLOT  Map of the A minus B power difference, with the hits marked.
%
% Usage:
%   fig = nullpow_plot(res)
%
% Rows are channels, columns frequencies; color is the difference in dB.
% Dots mark the channel-frequency tests that pass the corrected threshold.
%
% See also: nullpow, pop_nullpow
%
% Copyright (c) 2026 Jason Almasy. BSD-3-Clause license (see LICENSE).

fig = figure('name', 'Null-baseline band power', 'color', 'w');
imagesc(res.freqs, 1:numel(res.chans), res.diff_db);
lim = max(abs(res.diff_db(:)));
if lim > 0
    caxis([-lim lim]);
end
colorbar;
hold on
[r, c] = find(res.sig);
if ~isempty(r)
    plot(res.freqs(c), r, 'k.', 'markersize', 14);
end
hold off
set(gca, 'ytick', 1:numel(res.chans), 'yticklabel', res.chan_labels, 'ydir', 'normal');
xlabel('Frequency (Hz)');
ylabel('Channel');
title(sprintf('A minus B (dB), %d vs %d %ss; dots: %s p < %g', res.n_a, res.n_b, ...
    res.unit, res.correction, res.alpha));
end
