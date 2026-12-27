function vers = eegplugin_nullbaseline(fig, trystrs, catchstrs)
% EEGPLUGIN_NULLBASELINE  EEGLAB plugin: coherence against a surrogate null,
% and band power by label permutation.
%
% Adds two items to the EEGLAB Tools menu:
%   "Null-baseline coherence (surrogates)" calls pop_nullcoh (nullcoh);
%   "Null-baseline band power (label permutation)" calls pop_nullpow (nullpow).
% From the command line, nullcoh_contrast compares coherence between two
% conditions across subjects through EEGLAB's statcond.
%
% Copyright (c) 2026 Jason Almasy. BSD-3-Clause license (see LICENSE).

vers = 'nullbaseline0.5.1';
if nargin < 3
    error('eegplugin_nullbaseline requires 3 arguments');
end

% add this folder to the path if EEGLAB has not already
p = fileparts(which('eegplugin_nullbaseline.m'));
if ~exist('pop_nullcoh', 'file')
    addpath(p);
end

menu = findobj(fig, 'tag', 'tools');
comcall = [trystrs.no_check '[EEG, LASTCOM] = pop_nullcoh(EEG);' catchstrs.store_and_hist];
uimenu(menu, 'label', 'Null-baseline coherence (surrogates)', ...
    'callback', comcall, 'separator', 'on');
compow = [trystrs.no_check '[EEG, LASTCOM] = pop_nullpow(EEG);' catchstrs.store_and_hist];
uimenu(menu, 'label', 'Null-baseline band power (label permutation)', ...
    'callback', compow);
end
